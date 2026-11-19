/*
The MIT License (MIT)

Copyright (c) 2026 Pierre Lindenbaum

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

*/
package com.github.lindenb.jvarkit.tools.minisvcaller;

import java.io.IOException;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashSet;
import java.util.List;
import java.util.Optional;
import java.util.Set;
import java.util.regex.Pattern;
import java.util.stream.Collectors;

import org.apache.commons.math3.stat.descriptive.rank.Median;

import com.beust.jcommander.Parameter;
import com.beust.jcommander.ParametersDelegate;
import com.github.lindenb.jvarkit.bed.BedLineReader;
import com.github.lindenb.jvarkit.bio.SequenceDictionaryUtils;
import com.github.lindenb.jvarkit.io.IOUtils;
import com.github.lindenb.jvarkit.jcommander.Launcher;
import com.github.lindenb.jvarkit.jcommander.Program;
import com.github.lindenb.jvarkit.lang.StringUtils;
import com.github.lindenb.jvarkit.locatable.SimpleInterval;
import com.github.lindenb.jvarkit.log.Logger;
import com.github.lindenb.jvarkit.math.DiscreteMedian;
import com.github.lindenb.jvarkit.samtools.BAMUtils;
import com.github.lindenb.jvarkit.samtools.SAMRecordDefaultFilter;
import com.github.lindenb.jvarkit.util.JVarkitVersion;
import com.github.lindenb.jvarkit.util.bio.fasta.ContigNameConverter;
import com.github.lindenb.jvarkit.util.picard.GenomicSequence;
import com.github.lindenb.jvarkit.variant.variantcontext.writer.WritingVariantsDelegate;

import htsjdk.samtools.AlignmentBlock;
import htsjdk.samtools.Cigar;
import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.SAMTag;
import htsjdk.samtools.SAMUtils;
import htsjdk.samtools.SamFiles;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import htsjdk.samtools.reference.ReferenceSequenceFile;
import htsjdk.samtools.util.CloseableIterator;
import htsjdk.samtools.util.CoordMath;
import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.IntervalTreeMap;
import htsjdk.samtools.util.Locatable;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import htsjdk.variant.variantcontext.VariantContextComparator;
import htsjdk.variant.variantcontext.writer.VariantContextWriter;
import htsjdk.variant.vcf.VCFConstants;
import htsjdk.variant.vcf.VCFHeader;
import htsjdk.variant.vcf.VCFHeaderLine;
import htsjdk.variant.vcf.VCFHeaderLineType;
import htsjdk.variant.vcf.VCFInfoHeaderLine;
import htsjdk.variant.vcf.VCFStandardHeaderLines;


/**
BEGIN_DOC

Input is either:

  * one fileof samtools depth output. All 'N' samples in one file.
  * 'N' files (samtools depth output AND/OR bigwig/bigbed [experimental not tested] ). One samples in per file. REF dictionary is required. List of file can be specified if input ends with '.list' 

bigbed and bigwig have not been tested; Bigbed shouldn't have overlapping regions...

## Example

```
samtools depth -r '1:1234-567' *.bam |\
	java -jar dist/naivecnvdetector.jar  > out.tsv
```


END_DOC

 */
@Program(name="minisvcaller",
	description="experimental CNV detection for multiple samples.",
	keywords= {"cnv","bam","sam","sv"}
	)
public class MiniSVCaller extends Launcher
	{
	private static final Logger LOG = Logger.of(MiniSVCaller.class);
	
	@Parameter(names={"-o","--out"},description=OPT_OUPUT_FILE_OR_STDOUT)
	private Path outputFile=null;


	@Parameter(names={"-R","-reference"},description=INDEXED_FASTA_REFERENCE_DESCRIPTION)
	private List<String> references = new ArrayList<>();
	@Parameter(names={"-B","--bed"},description="Optional BED file. SV should overlap this bed.")
	private Path bedFile = null;
	@Parameter(names={"--chrom-regex"},description="Only consider the chromosomes matching the following regular expression.")
	private String chromRegex="(chr)?[0-9XY]+";
	@Parameter(names={"--exclude-bed","--exclude"},description="skip reads pverlapping that bed file")
	private Path excludeBedFile = null;
	@Parameter(names={"--mapq"},description="min mapping quality.")
	private int min_mapq = 10;
	@Parameter(names={"--debug"},description="do debug",hidden = true)
	private boolean debug_flag = false;
	@ParametersDelegate
	private WritingVariantsDelegate writingVariants = new WritingVariantsDelegate();


	private static class BamInfo {
		Path bamPath;
		Path reference;
		String sample;
		double median_insert_size = -1;
	}
	
	private static interface BreakPoint {
		}
	private static class Translocation implements BreakPoint {
		Locatable loc1;
		Locatable loc2;
		}
	
	private static class StrangeInsertSize implements BreakPoint {
		int start;
		int end;
		@Override
		public String toString() {
			return "LargInsert("+start+","+end+")";
			}
		}
	
	private static class SameStrandReads implements BreakPoint {
		int start;
		int end;
		@Override
		public String toString() {
			return "SameStrandReads("+start+","+end+")";
			}
		}
	private static class LargeInversion implements BreakPoint {
		int start;
		int end;
		int n_clipped5;
		int n_clipped3;
		@Override
		public String toString() {
			return "LargeInversion("+start+","+end+")";
			}
		}
	
	private static class Insertion implements BreakPoint {
		int pos;
		int length;
		@Override
		public String toString() {
			return "Insertion("+pos+"/"+length+")";
			}
		}
	
	
	private static class DelOrDup implements BreakPoint {
		int start;
		int end;
		@Override
		public String toString() {
			return "DelOrDup("+start+","+end+")";
			}
		}

	private static class BigClip implements BreakPoint {
		int start;
		int end;
		int negativeStrand;
		@Override
		public String toString() {
			return "BigClip("+start+","+end+")";
			}
		}


	/** open iterator for main SamReader */
	private CloseableIterator<SAMRecord> makeIterator(
			final SamReader sr,
			final SAMSequenceRecord main_samsequence_record,
			final ContigNameConverter main_ctg_converer)
	{
		final SAMFileHeader header=sr.getFileHeader();
		final SAMSequenceDictionary dict = SequenceDictionaryUtils.extractRequired(header);

		if(this.bedFile==null && StringUtils.isBlank(this.chromRegex)) {
			return sr.queryOverlapping(
					QueryInterval.optimizeIntervals(
						dict.getSequences().stream()
						.filter(SSR->!StringUtils.isBlank(main_ctg_converer.apply(SSR.getContig())))
						.filter(SSR->main_ctg_converer.apply(SSR.getContig()).equals(main_samsequence_record.getContig()))
						.map(SSR->new QueryInterval(dict.getSequenceIndex(SSR.getContig()), 1, SSR.getEnd()))
						.toArray(X->new QueryInterval[X])
						)
					);
			}
		else if(this.bedFile==null) {
			return sr.queryOverlapping(
				QueryInterval.optimizeIntervals(
					dict.getSequences().stream()
						.filter(SSR->SSR.getContig().matches(this.chromRegex) && !StringUtils.isBlank(main_ctg_converer.apply(SSR.getContig())))
						.filter(SSR->main_ctg_converer.apply(SSR.getContig()).equals(main_samsequence_record.getContig()))
						.map(SSR->new QueryInterval(dict.getSequenceIndex(SSR.getContig()), 1, SSR.getEnd()))
						.toArray(X->new QueryInterval[X])
					)
				);
			}
		else
			{
			try(BedLineReader blr = BedLineReader.openPath(this.bedFile)) {
				blr.setContigNameConverter(dict);
				return sr.queryOverlapping(
						QueryInterval.optimizeIntervals(
							blr.stream()
								.filter(BED->BED.getContig().matches(this.chromRegex))
								.filter(BED->!StringUtils.isBlank(main_ctg_converer.apply(BED.getContig())))
								.filter(SSR->main_ctg_converer.apply(SSR.getContig()).equals(main_samsequence_record.getContig()))
								.map(BED->new QueryInterval(dict.getSequenceIndex(BED.getContig()), BED.getStart(), BED.getEnd()))
								.toArray(X->new QueryInterval[X])
							)
						);
				}
			}
		}
	
	
	private boolean cigarHasLargeClip(final Cigar c) {
		if(c==null) return false;
		final int min_clip=10;
		return c.getCigarElements().stream().filter(CE->CE.getOperator().equals(CigarOperator.S)).anyMatch(CE->CE.getLength()>=min_clip);
		}
	
	private boolean overlap(int start1,int end1, int start2,int end2) {
		if(!CoordMath.overlaps(start1, end1, start2, end2)) return false;
		double min = CoordMath.getLength(Math.max(start1, start2), Math.min(end1, end2));
		double L1 = CoordMath.getLength(start1, end1);
		double L2 = CoordMath.getLength(start2, end2);
		double ratio = 0.8;
		return (min/L1)>=0.9 && (min/L2)>=ratio;
		}
	
	private static class CoverageInfo {
		double medianIn;
		double medianOut;
		}
	
	private CoverageInfo getCoverage(final SamReader samReader,final SAMSequenceDictionary dict, final Locatable r) throws IOException {
		final SAMSequenceRecord ssr = dict.getSequence(r.getContig());
		final Locatable extended = new SimpleInterval(
				r.getContig(),
				Math.max(1,r.getStart() -r.getLengthOnReference()),
				Math.max(ssr.getEnd(), r.getEnd() + r.getLengthOnReference())
				);
		final int[] coverage = new int[extended.getLengthOnReference()];
		try(CloseableIterator<SAMRecord> iter= samReader.queryOverlapping(extended.getContig(), extended.getStart(), extended.getEnd())) {
			while(iter.hasNext()) {
				final SAMRecord rec = iter.next();
				if(!SAMRecordDefaultFilter.accept(rec, this.min_mapq)) continue;
				for(AlignmentBlock ab:rec.getAlignmentBlocks()) {
					for(int x=0;x< ab.getLength();++x) {
						int p = ab.getReferenceStart()+x;
						if(p< extended.getStart()) continue;
						if(p> extended.getEnd()) break;
						int i = p-extended.getStart();
						if(i<0) continue;
						if(i>= coverage.length) break;
						coverage[i]++;
						}
					}
				}
			}
		DiscreteMedian<Integer> dmOut= new DiscreteMedian<Integer>();
		DiscreteMedian<Integer> dmIn= new DiscreteMedian<Integer>();
		for(int i=0;i< coverage.length;i++) {
			int p = extended.getStart()+i;
			if(p< r.getStart() || p> r.getEnd()) {
				dmOut.add(coverage[i]);
				}
			else
				{
				dmIn.add(coverage[i]);
				}
			}
		final CoverageInfo cov_info = new CoverageInfo();
		cov_info.medianIn  = dmIn.getMedian().orElse(-1);
		cov_info.medianOut = dmOut.getMedian().orElse(-1);
		return cov_info;
		}
	
	private void digest(
			final BamInfo bi,
			final SAMSequenceRecord out_chromosome,
			final String my_chromosome,
			final SamReader samReader,
			final SAMSequenceDictionary dict,
			final List<BreakPoint> breakpoints,
			final List<Candidate> candidates,
			final IntervalTreeMap<List<Candidate>> candidateMap
			) throws IOException {
			for(;;) {
				DelOrDup deldup = (DelOrDup)breakpoints.stream().filter(O -> O instanceof DelOrDup).findAny().orElse(null);
				if(deldup==null) break;
				Interval r = new Interval(my_chromosome,deldup.start,deldup.end);
				int i=0;
				while(i< breakpoints.size()) {
					BreakPoint bp0 = breakpoints.get(i);
					if(bp0 instanceof DelOrDup) {
						DelOrDup other= DelOrDup.class.cast(bp0);
						if(!overlap(r.getStart(),r.getEnd(),other.start,other.end)) {
							i++;
							}
						else
							{
							breakpoints.remove(i);
							}
						continue;
						}
					else if(bp0 instanceof StrangeInsertSize) {
						StrangeInsertSize other= StrangeInsertSize.class.cast(bp0);
						if(!overlap(r.getStart(),r.getEnd(),other.start,other.end)) {
							i++;
							}
						else
							{
							breakpoints.remove(i);
							}
						continue;
						}
					else if(bp0 instanceof SameStrandReads) {
						SameStrandReads other= SameStrandReads.class.cast(bp0);
						if(
							(other.start < r.getStart() && other.end > r.getStart()) ||
							(other.start < r.getEnd () && other.end > r.getEnd())
							) {
							breakpoints.remove(i);
							}
						else
							{
							i++;
							}
						continue;
						}
					
					}
				
				getCoverage(samReader,dict,r);
				
				final Allele REF= Allele.REF_N;
				final Allele ALT = Allele.create("<DEL>", false);
				VariantContextBuilder vcb= new VariantContextBuilder("sv", out_chromosome.getContig(), r.getStart(), r.getEnd(), Arrays.asList(REF,ALT));
				vcb.attribute(VCFConstants.SVTYPE,"DEL");
				vcb.attribute(VCFConstants.END_KEY,r.getEnd());
				vcb.attribute("SVLEN",r.getLengthOnReference());
				
				
				
				
				Genotype gt= new GenotypeBuilder(bi.sample, Arrays.asList(REF,ALT)).make();
				vcb.genotypes(Collections.singleton(gt));
				
				final VariantContext ctx = vcb.make();
				Candidate best= candidateMap.getOverlapping(ctx).stream().flatMap(L->L.stream()).
						filter(C->C.isSame(ctx)).
						findAny().
						orElse(null);
					
				
				if(best==null) {
					best=new Candidate(ctx);
					final Interval rctx=new Interval(ctx);
					List<Candidate> L = candidateMap.get(rctx);
					if(L==null) {
						L=new ArrayList<>();
						 candidateMap.put(rctx,L);
						}
					L.add(best);
					candidates.add(best);
					}
				else
					{
					best.variants.add(ctx);
					}
				}
			}
	
	private String toString(final SAMRecord rec) {
		return rec.getContig()+":"+rec.getStart()+"-"+rec.getEnd()+"("+(rec.getReadNegativeStrandFlag()?"-":"+")+"):"+rec.getCigarString()+" <=> "+
					rec.getMateReferenceName()+":"+rec.getMateAlignmentStart()+"-"+BAMUtils.getMateEnd(rec)+"("+(rec.getMateNegativeStrandFlag()?"-":"+")+")"+
					(rec.hasAttribute(SAMTag.MC)? ":"+rec.getAttribute(SAMTag.MC):"")+
					(rec.hasAttribute(SAMTag.SA)? " SA:"+rec.getAttribute(SAMTag.SA):"")
					;
		}
	
	private void scanSV(
			final BamInfo bi,
			final SAMSequenceRecord chromosome,
			final List<Locatable> exclude_intervals,
			final ContigNameConverter main_ctg_converter,
			final List<Candidate> candidates,
			final IntervalTreeMap<List<Candidate>> candidateMap
			) throws IOException {
		final Pattern contigRegex = Pattern.compile(this.chromRegex);
		final SamReaderFactory srf =  super.createSamReaderFactory()
				.validationStringency(ValidationStringency.LENIENT)
				.referenceSequence(bi.reference)
				;
		final IntervalTreeMap<Boolean> excludeMap= new IntervalTreeMap<>();
		final double insert_size_factor=2.0;
		final int max_sv_length = 1_000_000;
		try(ReferenceSequenceFile referenceSequenceFile = new IndexedFastaSequenceFile(bi.reference)) {
			try(SamReader sr1 = srf.open(bi.bamPath)) {
				final SAMFileHeader header = sr1.getFileHeader();
				final SAMSequenceDictionary dict= SequenceDictionaryUtils.extractRequired(header);
				final ContigNameConverter ctgConvert = ContigNameConverter.fromOneDictionary(dict);
				final String my_chromosome = chromosome.getContig();
				if(StringUtils.isBlank(my_chromosome)) return;//chromosome not in that BAM
				final List<BreakPoint> breakpoints = new ArrayList<>();
				exclude_intervals
					.stream()
					.filter(R->!StringUtils.isBlank(ctgConvert.apply(R.getContig())))
					.map(R->new Interval(ctgConvert.apply(R.getContig()),R.getStart(),R.getEnd()))
					.forEach(R->excludeMap.put(R,Boolean.TRUE));
				for(SAMSequenceRecord ssr: dict.getSequences()) {
					if(StringUtils.isBlank(main_ctg_converter.apply(ssr.getContig()))) {
						excludeMap.put(new Interval(ssr),Boolean.TRUE);
						}
					}
				
				if(bi.median_insert_size <0 ) {
					if(this.debug_flag) {
						LOG.debug("scanning for mediann insert size");
						}
					final int MAX_INSERT_SIZE_COUNT = 100_000;
					final List<Double> insert_lengths = new ArrayList<>();
					try(CloseableIterator<SAMRecord> iter1= sr1.iterator()) {
						while(iter1.hasNext() && insert_lengths.size()< MAX_INSERT_SIZE_COUNT) {
							final SAMRecord rec = iter1.next();
							if(rec.getReadUnmappedFlag()) continue;
							if(!rec.getReadPairedFlag()) continue;
							if(rec.getReadUnmappedFlag()) continue;
							if(!rec.getProperPairFlag()) continue;
							if(rec.isSecondaryOrSupplementary()) continue;
							if(rec.getDuplicateReadFlag()) continue;
							if(rec.getMappingQuality() < this.min_mapq) continue;
							if(rec.getReadFailsVendorQualityCheckFlag()) continue;
							if(!rec.getContig().equals(rec.getMateReferenceName())) continue;
							if(!rec.getFirstOfPairFlag()) continue;//use only first
							if(!contigRegex.matcher(rec.getContig()).matches()) continue;
							if(excludeMap.containsOverlapping(rec)) continue;
							insert_lengths.add((double)Math.abs(rec.getInferredInsertSize()));
							}
						}
					
					if(insert_lengths.size()==0) {
						bi.median_insert_size = -1;
						}
					else
						{
						bi.median_insert_size = new Median().evaluate(insert_lengths.stream().mapToDouble(V->V.doubleValue()).toArray());
						}
					if(this.debug_flag) {
						LOG.debug("median_insert_size "+bi.median_insert_size);
						}
					}
				
				GenomicSequence genomicSeq = null;
				
				try(CloseableIterator<SAMRecord> iter1= makeIterator(sr1,chromosome,main_ctg_converter)) {
					try(SamReader sr2 = srf.open(bi.bamPath)) {
						for(;;) {
							final SAMRecord rec = iter1.hasNext()?iter1.next():null;
							if(rec!=null && rec.getReadUnmappedFlag()) continue;
							if(rec!=null && !contigRegex.matcher(rec.getContig()).matches()) continue;
							
							
							if(rec==null) {
								if(!breakpoints.isEmpty()) {
									digest(bi,chromosome,my_chromosome,sr2,dict,breakpoints,candidates,candidateMap);
									breakpoints.clear();
									}
								break;
								}
							
							
							
							if(rec.getReadFailsVendorQualityCheckFlag()) continue;
							if(rec.isSecondaryOrSupplementary()) continue;
							if(rec.getDuplicateReadFlag()) continue;
							if(rec.getMappingQuality() < this.min_mapq) continue;
	
							if(excludeMap.containsOverlapping(rec)) continue;
							
							final List<SAMRecord> read_suppl = SAMUtils.getOtherCanonicalAlignments(rec).stream()
									.filter(SUPPL->!contigRegex.matcher(SUPPL.getContig()).matches())
									.filter(SUPPL->!excludeMap.containsOverlapping(SUPPL))
									.collect(Collectors.toList());
							
							
							boolean need_mate=false;
							if(!rec.isSecondaryOrSupplementary() && 
								rec.getReadPairedFlag() && 
								!rec.getMateUnmappedFlag()
								)
								{
								if( BAMUtils.getMateQuality(rec).orElse(255)>= this.min_mapq) continue;
								final Locatable mateLoc = BAMUtils.getMateInterval(rec);
								if(!contigRegex.matcher(mateLoc.getContig()).matches()) continue;
								if(excludeMap.containsOverlapping(mateLoc)) continue;
								if(!rec.contigsMatch(mateLoc)) {
									if(StringUtils.isBlank(main_ctg_converter.apply(mateLoc.getContig()))) continue;
									need_mate=true;
									}
								else if(CoordMath.getLength(rec.getAlignmentEnd(),rec.getMateAlignmentStart())  > max_sv_length) {
									continue;
									}
								else if(rec.getAlignmentEnd() < rec.getMateAlignmentStart() && 
										CoordMath.getLength(rec.getAlignmentEnd(),rec.getMateAlignmentStart())  < max_sv_length && 
										CoordMath.getLength(rec.getAlignmentEnd(),rec.getMateAlignmentStart()) > bi.median_insert_size*insert_size_factor)
									{
									need_mate=true;
									}
								else if(rec.getAlignmentEnd() < rec.getMateAlignmentStart() && 
									rec.getReadNegativeStrandFlag()==rec.getMateNegativeStrandFlag()) {
									need_mate=true;
									}
								else if(rec.getAlignmentStart() < rec.getMateAlignmentStart() ||
										(rec.getAlignmentStart() == rec.getMateAlignmentStart() && rec.getFirstOfPairFlag()))
									{
									final Cigar mateCigar = SAMUtils.getMateCigar(rec);
									if(mateCigar!=null && cigarHasLargeClip(mateCigar)) {
										need_mate = true;
										}
									}
								}
							final SAMRecord mate;
							final List<SAMRecord> mate_suppl;

							if(need_mate) {
								if(this.debug_flag) {
									LOG.debug("query mate for "+toString(rec));
									}
								mate = sr2.queryMate(rec);
								if(this.debug_flag) {
									if(mate==null) {
										LOG.debug("cannot get mate for "+toString(rec));
										}
									else
										{
										LOG.info("got mate for "+toString(mate));
										}
									}
								//test again because end may be unknown
								if(mate!=null && excludeMap.containsOverlapping(mate)) continue;
								if(mate!=null && mate.getMappingQuality() < this.min_mapq) continue;
								mate_suppl = SAMUtils.getOtherCanonicalAlignments(mate).stream()
										.filter(SUPPL->!contigRegex.matcher(SUPPL.getContig()).matches())
										.filter(SUPPL->!excludeMap.containsOverlapping(SUPPL))
										.collect(Collectors.toList());
								}
							else
								{
								mate = null;
								mate_suppl = Collections.emptyList();
								}
							
							if(mate!=null) {
								// insert size is over median insert_length
								if(rec.contigsMatch(mate) &&
									rec.getAlignmentEnd() < mate.getAlignmentStart() &&
									CoordMath.getLength(rec.getAlignmentEnd(),mate.getAlignmentStart())> bi.median_insert_size*insert_size_factor) {
									final StrangeInsertSize si = new StrangeInsertSize();
									si.start= rec.getAlignmentEnd();
									si.end  = rec.getMateAlignmentStart();
									if(this.debug_flag) {
										LOG.debug(si.toString());
										}
									breakpoints.add(si);
									}
								// RR or FF paired reads
								if(rec.contigsMatch(mate) &&
									rec.getAlignmentEnd() < mate.getAlignmentStart() &&
									rec.getReadNegativeStrandFlag()==mate.getReadNegativeStrandFlag()
									) {
									final SameStrandReads si = new SameStrandReads();
									si.start= rec.getAlignmentEnd();
									si.end  = rec.getMateAlignmentStart();
									if(this.debug_flag) {
										LOG.debug(si.toString());
										}
									breakpoints.add(si);
									}
								//translocation
								if(!rec.contigsMatch(mate)) {
									final Translocation tr= new Translocation();
									tr.loc1=new SimpleInterval(rec);
									tr.loc2=new SimpleInterval(mate);
									if(this.debug_flag) {
										LOG.debug(tr.toString());
										}
									breakpoints.add(tr);
									}
								}
							
							
							if(mate!=null && 
								rec.contigsMatch(mate) &&
								!rec.getReadNegativeStrandFlag() &&
								rec.getMateNegativeStrandFlag() &&
								rec.getAlignmentEnd() < mate.getAlignmentStart()) {
								final int min_dist = 10;
								//   ----||--------------||-----
								//   =======>         <=======
								// .
								
								int n1 = (int)read_suppl.stream()
										.filter(SUPPL-> SUPPL.contigsMatch(rec))
										.filter(SUPPL->SUPPL.getReadNegativeStrandFlag())
										.filter(SUPPL-> Math.abs(SUPPL.getEnd() - mate.getStart()) < min_dist)
										.count();
								int n2 = (int)mate_suppl.stream()
										.filter(SUPPL-> SUPPL.contigsMatch(rec))
										.filter(SUPPL->!SUPPL.getReadNegativeStrandFlag())
										.filter(SUPPL-> Math.abs(rec.getEnd() - SUPPL.getStart()) < min_dist)
										.count();
								if(n1>0 ||n2>0) {
									final LargeInversion li=new LargeInversion();
									li.start= rec.getAlignmentEnd();
									li.end = mate.getAlignmentStart();
									if(this.debug_flag) {
										LOG.debug(li.toString());
										}
									breakpoints.add(li);
									}
								else 
									{
									/* search both DEL or DUP boundaries */
									n1 = (int)read_suppl.stream()
											.filter(SUPPL-> SUPPL.contigsMatch(rec))
											.filter(SUPPL-> Math.abs(SUPPL.getEnd() - mate.getStart()) < min_dist)
											.count();
									n2 = (int)mate_suppl.stream()
											.filter(SUPPL-> SUPPL.contigsMatch(rec))
											.filter(SUPPL-> Math.abs(rec.getEnd() - SUPPL.getStart()) < min_dist)
											.count();
									final DelOrDup li=new DelOrDup();
									li.start= rec.getAlignmentEnd();
									li.end = mate.getAlignmentStart();
									if(this.debug_flag) {
										LOG.debug(li.toString());
										}
									breakpoints.add(li);
									}
								}
							
							//scan insertions
							final Cigar cigar = rec.getCigar();
							int ref1 = rec.getAlignmentStart();
							for(int i=0;i< cigar.numCigarElements();i++) {
								CigarElement ce = cigar.getCigarElement(i);
								final CigarOperator op = ce.getOperator();
								final int min_insert_size=10;
								// insertion is bounded by two alignment, otherwise, could be an inversion
								if(op.equals(CigarOperator.INSERTION) && 
									ce.getLength()>= min_insert_size &&
									i>0 && i+1< cigar.numCigarElements() &&
									cigar.getCigarElement(i-1).getOperator().isAlignment() &&
									cigar.getCigarElement(i+1).getOperator().isAlignment() 
									) {
									final Insertion ins = new Insertion();
									ins.pos = ref1;
									ins.length = ce.getLength();
									if(this.debug_flag) {
										LOG.debug(ins.toString());
										}
									breakpoints.add(ins);
									}
								if(op.consumesReferenceBases()) {
									ref1+=ce.getLength();
									}
								}
							final int min_clip_size=10;
							// simple bnd
							if(rec.getUnclippedStart() >0 &&
								rec.getUnclippedStart() + min_clip_size <= rec.getStart()) {
								final BigClip bc = new BigClip();
								bc.start=rec.getUnclippedStart();
								bc.end = rec.getStart()-1;
								
								if(this.debug_flag) {
									LOG.debug(bc.toString());
									}
								breakpoints.add(bc);
								}
							
							// simple bnd
							if( rec.getEnd() + min_clip_size <= rec.getUnclippedEnd()) {
								final BigClip bc = new BigClip();
								bc.start=rec.getEnd()+1;
								bc.end = rec.getUnclippedEnd();
								if(this.debug_flag) {
									LOG.debug(bc.toString());
									}
								breakpoints.add(bc);
								}
							}
						}
					}
				}
			}
		}
	
	private Path findReferenceForBam(final Path bamPath,final List<Path> references) {
		final Optional<Path> optFasta= SequenceDictionaryUtils.findReferenceForBam(bamPath, references);
		return optFasta.orElseThrow(()-> new IllegalArgumentException("Cannot find REFerence for "+bamPath+"."));
		}
	
	private static class Candidate {
		final List<VariantContext> variants = new ArrayList<>();
		Candidate(VariantContext archetype) {
			this.variants.add(archetype);
			}
		VariantContext getArchetype() {
			return this.variants.get(0);
			}
		boolean isSame(VariantContext ctx) {
			return false;
			}
		VariantContext make() {
			VariantContextBuilder vcb=new VariantContextBuilder(getArchetype());
			final List<Genotype> genotypes = variants.
					stream().
					flatMap(V->V.getGenotypes().stream()).
					filter(G->G.isCalled()).
					collect(Collectors.toList());
			vcb.genotypes(genotypes);
			
			return vcb.make();
			}
		}
	
	@Override
	public int doWork(final List<String> args) {		
		try {
			final List<Path> all_references = IOUtils.unrollPaths(this.references);
			if(all_references.isEmpty()) {
				LOG.error("no reference was defined");
				return -1;
				}
			final SamReaderFactory srf =  super.createSamReaderFactory().
					validationStringency(ValidationStringency.LENIENT)
					;
			
			final Path main_reference_path= all_references.get(0);
			final SAMSequenceDictionary main_dict = SequenceDictionaryUtils.extractRequired(main_reference_path);
			final ContigNameConverter main_contig_converter = ContigNameConverter.fromOneDictionary(main_dict);
				
			
			final List<BamInfo> bams = new ArrayList<>();
			for(Path bamPath : IOUtils.unrollPaths(args)) {
				final BamInfo bi = new BamInfo();
				bi.bamPath=bamPath;
				bi.reference = findReferenceForBam(bamPath,all_references);
				if(SamFiles.findIndex(bi.bamPath)==null) {
					LOG.error("cannot find index for "+bamPath);
					return -1;
					}
				final SAMFileHeader header= srf.referenceSequence(bi.reference).getFileHeader(bi.bamPath);
				bi.sample = BAMUtils.getSampleName(header, bamPath);
				
				if(bams.stream().anyMatch(B->B.sample.equals(bi.sample))) {
					LOG.error("duplicate sample "+bi.sample);
					return -1;
					}
				
				bams.add(bi);
				}
			final List<Locatable> exclude_intervals;
			if(this.excludeBedFile!=null) {
				try(BedLineReader blr = BedLineReader.openPath(this.excludeBedFile)) {
					exclude_intervals = blr.stream().map(R->new SimpleInterval(R)).collect(Collectors.toList());
					}
				}
			else
				{
				exclude_intervals = Collections.emptyList();
				}
			
			final Set<VCFHeaderLine> metaData=new HashSet<>();
			metaData.add(VCFStandardHeaderLines.getInfoLine(VCFConstants.END_KEY,true));
			metaData.add(VCFStandardHeaderLines.getFormatLine(VCFConstants.GENOTYPE_KEY,true));
			metaData.add(new VCFInfoHeaderLine("SVLEN", 1, VCFHeaderLineType.Integer, "SV length"));
			metaData.add(new VCFInfoHeaderLine("SVTYPE", 1, VCFHeaderLineType.String, "SV type"));
			final VCFHeader vcfHeader=new  VCFHeader(
					metaData,
					bams.stream().map(B->B.sample).sorted().collect(Collectors.toList())
					);
			vcfHeader.setSequenceDictionary(main_dict);
			JVarkitVersion.getInstance().addMetaData(this, vcfHeader);
			
			
			try(VariantContextWriter vcw = this.writingVariants.dictionary(main_dict).open(this.outputFile)) {
				vcw.writeHeader(vcfHeader);
				for(SAMSequenceRecord ssr : main_dict.getSequences()) {
					if(!ssr.getContig().matches(this.chromRegex)) continue;
					if(debug_flag) {
						LOG.debug("Scanning chromosome "+ssr.getContig());
						}
					List<Candidate> candidates = new ArrayList<>();
					final IntervalTreeMap<List<Candidate>> candidateMap = new IntervalTreeMap<>();

					
					for(BamInfo bi:bams) {
						scanSV(bi,ssr,exclude_intervals,main_contig_converter,candidates,candidateMap);
						}
					
					
						
					if(debug_flag) {
						LOG.debug(" chromosome "+ssr.getContig()+" N="+candidates.size());
						}
					
					for(VariantContext ctx : candidates.stream().map(C->C.make()).sorted(new VariantContextComparator(main_dict)).collect(Collectors.toList())) {
						vcw.add(ctx);
						}
					
					}
				}
			
		
			
			return 0;
			}
		catch(final Exception err)
			{
			LOG.error(err);
			return -1;
			}
		
		}
	
	
	
	
	
	
	
	public static void main(final String[] args) {
		new MiniSVCaller().instanceMainWithExit(args);
		}
	}
