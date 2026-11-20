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
import java.util.OptionalDouble;
import java.util.Set;
import java.util.regex.Pattern;
import java.util.stream.Collectors;
import java.util.stream.DoubleStream;

import org.apache.commons.math3.stat.descriptive.rank.Median;

import com.beust.jcommander.Parameter;
import com.beust.jcommander.ParametersDelegate;
import com.github.lindenb.jvarkit.bed.BedLineReader;
import com.github.lindenb.jvarkit.bio.DistanceParser;
import com.github.lindenb.jvarkit.bio.SequenceDictionaryUtils;
import com.github.lindenb.jvarkit.io.IOUtils;
import com.github.lindenb.jvarkit.jcommander.Launcher;
import com.github.lindenb.jvarkit.jcommander.NoSplitter;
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
import htsjdk.variant.vcf.VCFFormatHeaderLine;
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
	@Parameter(names={"--median-insert-size"},description="set the median insert size. Otherwise of if lower than 1, the program will scan a few reads to get an approximate value")
	private int user_fixed_median_insert_size = -1;
	@Parameter(names={"--max-sv-length"},description="skip SV larger than 'x'." + DistanceParser.OPT_DESCRIPTION, splitter = NoSplitter.class, converter = DistanceParser.StringConverter.class)
	private int max_sv_length = 1_000_000;
	@ParametersDelegate
	private WritingVariantsDelegate writingVariants = new WritingVariantsDelegate();

	
	//report a strange size if insertisze > (median insert size * x )
	private final double insert_size_factor=3.0;
	private static short TYPE_STRANGE_SIZE = 1;
	private static short TYPE_SAME_STRAND  = 2;
	private static short TYPE_INSERTION    = 3;
	private static short TYPE_DELDUP       = 4;
	private static short TYPE_LARG_INV     = 5;
	
	private static class BamInfo {
		Path bamPath;
		Path reference;
		String sample;
		double median_insert_size = -1;
		
		SamReader open() {
			return SamReaderFactory.make()
					.validationStringency(ValidationStringency.LENIENT)
					.referenceSequence(this.reference)
					.open(this.bamPath);
			}
		
	}
	
	private static interface BreakPoint {
		}
	
	private static class StartEnd implements BreakPoint {
		short type;
		int start;
		int end;
		StartEnd(int start,int end,short type) {
			this.start = start;
			this.end = end;
			this.type = type;
			}
		@Override
		public String toString() {
			return "StartEnd("+start+" - "+end+":type:"+type+")";
			}
		}
	
	
	
	private static class Translocation implements BreakPoint {
		Locatable loc1;
		Locatable loc2;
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

	private static class BufferedSamReader {
		private final List<SAMRecord> buffer=new ArrayList<>();
		private Locatable lastInterval=null;
		final SamReader sr;
		BufferedSamReader(final SamReader sr) {
			this.sr=sr;
			}
		private void refill(Locatable loc) {
			buffer.clear();
			final int extend= 1_000;
			lastInterval = new SimpleInterval(loc.getContig(),Math.max(1,loc.getStart()-extend),loc.getEnd()+extend);
			try(CloseableIterator<SAMRecord> iter=this.sr.queryOverlapping(lastInterval.getContig(), lastInterval.getStart(), lastInterval.getEnd())) {
				while(iter.hasNext()) {
					final SAMRecord rec=iter.next();
					if(rec.getReadUnmappedFlag()) continue;
					if(rec.isSecondaryOrSupplementary()) continue;
					buffer.add(rec);
					}
				}	
			}
		SAMRecord queryMate(final SAMRecord rec) {
			Locatable mateLoc = BAMUtils.getMateInterval(rec);
			if(lastInterval==null || !lastInterval.contains(mateLoc)) {
				refill(mateLoc);
				}
			for(SAMRecord rec2:buffer) {
				if(!rec2.getReadName().equals(rec.getReadName())) continue;
				if(rec2.getSecondOfPairFlag() && rec.getFirstOfPairFlag()) return rec2;
				if(rec2.getFirstOfPairFlag() && rec.getSecondOfPairFlag()) return rec2;
				}
			return null;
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
	
	/* calculate median from double stream */
	private static double median(final DoubleStream str) {
		return new Median().evaluate(str.toArray());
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
		// small segments are always merged
		if(L1< 100 && L2<100) return true;
		double ratio = 0.8;
		return (min/L1)>=ratio && (min/L2)>=ratio;
		}
	
	private static class CoverageInfo {
		double medianIn;
		double medianOut;
		}
	
	private CoverageInfo getCoverage(
			final SamReader samReader,
			final SAMSequenceDictionary dict,
			final Locatable r
			) throws IOException {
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
		final DiscreteMedian<Integer> dmOut= new DiscreteMedian<Integer>();
		final DiscreteMedian<Integer> dmIn= new DiscreteMedian<Integer>();
		for(int i=0;i< coverage.length;i++) {
			final int p = extended.getStart()+i;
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
	
	private void addCandidate(
			final VariantContext ctx,
			final List<Candidate> candidates,
			final IntervalTreeMap<List<Candidate>> candidateMap
			) {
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
			if(debug_flag) LOG.debug("disgest "+my_chromosome+" "+breakpoints.size());
			
			// INDEL
			for(;;) {
				final StartEnd deldup = breakpoints.stream().filter(O -> O instanceof StartEnd)
						.map(X->StartEnd.class.cast(X))
						.filter(SE->SE.type == TYPE_STRANGE_SIZE ||  SE.type == TYPE_DELDUP)
						.findAny()
						.orElse(null);
				if(deldup==null) break;
				final Interval r = new Interval(my_chromosome,deldup.start,deldup.end);
				int i=0;
				final List<StartEnd> L=new ArrayList<>();
				while(i< breakpoints.size()) {
					final BreakPoint bp0 = breakpoints.get(i);
					if(!(bp0 instanceof StartEnd))  {i++;continue;}
					final StartEnd startend= StartEnd.class.cast(bp0);
					if(startend.type!=TYPE_STRANGE_SIZE && startend.type!=TYPE_DELDUP)   {i++;continue;}
					if(!overlap(r.getStart(),r.getEnd(),startend.start,startend.end))   {i++;continue;}
					breakpoints.remove(i);
					L.add(startend);
					}
				final int start;
				final int end;
				//TYPE_DELDUP is more precise
				if(L.stream().anyMatch(SE->SE.type==TYPE_DELDUP)) {
					start= (int)median(L.stream().filter(SE->SE.type==TYPE_DELDUP).mapToDouble(V->V.start));
					end = (int)median(L.stream().filter(SE->SE.type==TYPE_DELDUP).mapToDouble(V->V.end));
					}
				else {
					start= (int)median(L.stream().mapToDouble(V->V.start));
					end = (int)median(L.stream().mapToDouble(V->V.end));
					}
				
				
				final String svtype="DEL";
				final Allele REF= Allele.REF_N;
				final Allele ALT = Allele.create("<"+svtype+">", false);
				VariantContextBuilder vcb= new VariantContextBuilder("sv", out_chromosome.getContig(),start,end, Arrays.asList(REF,ALT));
				vcb.attribute(VCFConstants.SVTYPE,svtype);
				vcb.attribute(VCFConstants.END_KEY,end);
				vcb.attribute("SVLEN",r.getLengthOnReference());
				
				final CoverageInfo cov=getCoverage(samReader,dict,new SimpleInterval(my_chromosome,start,end));

				
				final GenotypeBuilder gb= new GenotypeBuilder(bi.sample, Arrays.asList(REF,ALT));
				gb.attribute("MCI", cov.medianIn);
				gb.attribute("MCO", cov.medianOut);
				gb.attribute("NI", (int)L.stream().filter(SE->SE.type==TYPE_STRANGE_SIZE).count());
				gb.attribute("BK", (int)L.stream().filter(SE->SE.type==TYPE_DELDUP).count());
				
				Genotype gt= gb.make();
				vcb.genotypes(Collections.singleton(gt));
				
				final VariantContext ctx = vcb.make();
				addCandidate(ctx,candidates,candidateMap);
				}
			//INSERTION
			for(;;) {
				final StartEnd startend = breakpoints.stream().filter(O -> O instanceof StartEnd)
						.map(X->StartEnd.class.cast(X))
						.filter(SE->SE.type == TYPE_INSERTION)
						.findAny()
						.orElse(null);
				if(startend==null) break;
				int i=0;
				final List<StartEnd> L=new ArrayList<>();
				while(i< breakpoints.size()) {
					final BreakPoint bp0 = breakpoints.get(i);
					if(!(bp0 instanceof StartEnd))  {i++;continue;}
					final StartEnd ins= StartEnd.class.cast(bp0);
					if(ins.type!=TYPE_INSERTION)   {i++;continue;}
					if(!CoordMath.overlaps(ins.end,ins.end,startend.start,startend.end))   {i++;continue;}
					breakpoints.remove(i);
					L.add(ins);
					}
				final  int start=(int)median(L.stream().mapToDouble(V->V.start));
				final  int end = (int)median(L.stream().mapToDouble(V->V.end));
				
				final String svtype="INS";
				final Allele REF= Allele.REF_N;
				final Allele ALT = Allele.create("<"+svtype+">", false);
				VariantContextBuilder vcb= new VariantContextBuilder("sv", out_chromosome.getContig(),
						start,
						end,
						Arrays.asList(REF,ALT));
				vcb.attribute(VCFConstants.SVTYPE,svtype);
				vcb.attribute(VCFConstants.END_KEY,end);
				vcb.attribute("SVLEN",CoordMath.getLength(start, end));
				
				
				final GenotypeBuilder gb= new GenotypeBuilder(bi.sample, Arrays.asList(REF,ALT));
				gb.DP(L.size());
				
				Genotype gt= gb.make();
				vcb.genotypes(Collections.singleton(gt));
				
				final VariantContext ctx = vcb.make();
				addCandidate(ctx,candidates,candidateMap);
				}
			
			
			//INV
			for(;;) {
				final StartEnd startend = breakpoints.stream().filter(O -> O instanceof StartEnd)
						.map(X->StartEnd.class.cast(X))
						.filter(SE->SE.type == TYPE_LARG_INV)
						.findAny()
						.orElse(null);
				if(startend==null) break;
				int i=0;
				final List<StartEnd> L=new ArrayList<>();
				while(i< breakpoints.size()) {
					final BreakPoint bp0 = breakpoints.get(i);
					if(!(bp0 instanceof StartEnd))  {i++;continue;}
					final StartEnd inv= StartEnd.class.cast(bp0);
					if(inv.type!=TYPE_LARG_INV)   {i++;continue;}
					if(!overlap(inv.end,inv.end,startend.start,startend.end))   {i++;continue;}
					breakpoints.remove(i);
					L.add(inv);
					}
				final  int start=(int)median(L.stream().mapToDouble(V->V.start));
				final  int end = (int)median(L.stream().mapToDouble(V->V.end));
				
				final String svtype="INV";
				final Allele REF= Allele.REF_N;
				final Allele ALT = Allele.create("<"+svtype+">", false);
				VariantContextBuilder vcb= new VariantContextBuilder("sv", out_chromosome.getContig(),
						start,
						end,
						Arrays.asList(REF,ALT));
				vcb.attribute(VCFConstants.SVTYPE,svtype);
				vcb.attribute(VCFConstants.END_KEY,end);
				vcb.attribute("SVLEN",CoordMath.getLength(start, end));
				
				
				final GenotypeBuilder gb= new GenotypeBuilder(bi.sample, Arrays.asList(REF,ALT));
				gb.DP(L.size());
				
				Genotype gt= gb.make();
				vcb.genotypes(Collections.singleton(gt));
				
				final VariantContext ctx = vcb.make();
				addCandidate(ctx,candidates,candidateMap);
				}
			
			}
	
	private String toString(final SAMRecord rec) {
		return rec.getContig()+":"+rec.getStart()+"-"+rec.getEnd()+"("+(rec.getReadNegativeStrandFlag()?"-":"+")+"):"+rec.getCigarString()+" <=> "+
					rec.getMateReferenceName()+":"+rec.getMateAlignmentStart()+"-"+BAMUtils.getMateEnd(rec)+"("+(rec.getMateNegativeStrandFlag()?"-":"+")+")"+
					(rec.hasAttribute(SAMTag.MC)? ":"+rec.getAttribute(SAMTag.MC):"")+
					(rec.hasAttribute(SAMTag.SA)? " SA:"+rec.getAttribute(SAMTag.SA):"")
					;
		}
	
	
	private OptionalDouble computeMedianInsertSize(
			final BamInfo bi,
			final SamReader sr,
			final SAMSequenceDictionary dict,
			final Pattern contigRegex,
			final IntervalTreeMap<Boolean> excludeMap,
			final ContigNameConverter main_ctg_converter
			) throws IOException {
			if(this.debug_flag) {
				LOG.debug("scanning for median insert size");
				}
			final int MAX_INSERT_SIZE_COUNT = 100_000;
			final List<Double> insert_lengths = new ArrayList<>();
			try(CloseableIterator<SAMRecord> iter1= sr.queryOverlapping(
					QueryInterval.optimizeIntervals(
							dict.getSequences().stream()
								.filter(SR->!StringUtils.isBlank(main_ctg_converter.apply(SR.getContig())))
								.filter(SR->contigRegex.matcher(SR.getContig()).matches())
								.map(SR->new QueryInterval(SR.getSequenceIndex(), 1, SR.getEnd()))
								.toArray(X->new QueryInterval[X]))
							)
					) {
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
				return OptionalDouble.empty();
				}
			else
				{
				return OptionalDouble.of(median(insert_lengths.stream().mapToDouble(V->V.doubleValue())));
				}
			}
	
	private void scanSV(
			final BamInfo bi,
			final SAMSequenceRecord chromosome,
			final List<Locatable> exclude_intervals,
			final ContigNameConverter main_ctg_converter,
			final List<Candidate> candidates,
			final IntervalTreeMap<List<Candidate>> candidateMap
			) throws IOException {
		if(debug_flag) {
			LOG.debug("Scanning chromosome "+chromosome.getContig()+" for "+bi.sample);
			}
		final Pattern contigRegex = Pattern.compile(this.chromRegex);

		
		final IntervalTreeMap<Boolean> excludeMap= new IntervalTreeMap<>();
		
		
		try(ReferenceSequenceFile referenceSequenceFile = new IndexedFastaSequenceFile(bi.reference)) {
			try(SamReader sr1 = bi.open()) {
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
				if(bi.median_insert_size<0) {
					final OptionalDouble opt = computeMedianInsertSize(bi, sr1, dict, contigRegex, excludeMap, main_ctg_converter);
					if(opt.isEmpty()) {
						bi.median_insert_size=500;
						}
					else
						{
						bi.median_insert_size = opt.getAsDouble();
						}
					if(this.debug_flag) {
						LOG.debug("median_insert_size "+bi.median_insert_size);
						}
					}
				
				GenomicSequence genomicSeq = null;
				
				
				try(CloseableIterator<SAMRecord> iter1= makeIterator(sr1,chromosome,main_ctg_converter)) {
					try(SamReader raw_sr2 = bi.open()) {
						final BufferedSamReader sr2 = new BufferedSamReader(raw_sr2);
						for(;;) {
							final SAMRecord rec = iter1.hasNext()?iter1.next():null;
							if(rec!=null && rec.getReadUnmappedFlag()) continue;
							if(rec!=null && !contigRegex.matcher(rec.getContig()).matches()) continue;
							
							
							
							
							if(rec==null) {
								if(!breakpoints.isEmpty()) {
									digest(bi,chromosome,my_chromosome,raw_sr2,dict,breakpoints,candidates,candidateMap);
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
							
							
							final int abs_inferred_size = rec.getReadPairedFlag()?Math.abs(rec.getInferredInsertSize()):-1;
							
							
							boolean need_mate=false;
							if(!rec.isSecondaryOrSupplementary() && 
								rec.getReadPairedFlag() && 
								!rec.getMateUnmappedFlag()
								)
								{
								if( BAMUtils.getMateQuality(rec).orElse(255) < this.min_mapq) {
									continue;
									}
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
										abs_inferred_size < max_sv_length && 
										abs_inferred_size > bi.median_insert_size*this.insert_size_factor)
									{
									need_mate=true;
									}
								/* same orientation */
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
								
								mate = sr2.queryMate(rec);
								if(this.debug_flag) {
									if(mate==null) {
										LOG.debug("cannot get mate for "+toString(rec));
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
								//if(this.debug_flag) {
								//	LOG.debug(toString(rec)+" "+CoordMath.getLength(rec.getAlignmentEnd(),mate.getAlignmentStart())+" "+rec.getInferredInsertSize());
								//	}
								
								// insert size is over median insert_length
								if(rec.contigsMatch(mate) &&
									rec.getAlignmentEnd() < mate.getAlignmentStart() &&
									CoordMath.getLength(rec.getAlignmentEnd(),mate.getAlignmentStart())> bi.median_insert_size*insert_size_factor) {
									final BreakPoint si = new StartEnd(
											rec.getAlignmentEnd(),
											rec.getMateAlignmentStart(),
											TYPE_STRANGE_SIZE
											);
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
									final BreakPoint si = new StartEnd(
											rec.getAlignmentEnd(),
											rec.getMateAlignmentStart(),
											TYPE_SAME_STRAND
											);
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
									final BreakPoint si = new StartEnd(
											rec.getAlignmentEnd(),
											rec.getMateAlignmentStart(),
											TYPE_LARG_INV
											);
									if(this.debug_flag) {
										LOG.debug(si.toString());
										}
									breakpoints.add(si);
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
									if(n1>0 ||n2>0) {
										final BreakPoint si = new StartEnd(
												rec.getAlignmentEnd(),
												rec.getMateAlignmentStart(),
												TYPE_DELDUP
												);
										if(this.debug_flag) {
											LOG.debug(si.toString());
											}
										breakpoints.add(si);
										}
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
									final BreakPoint si = new StartEnd(
											ref1,
											ref1+ce.getLength()-1,
											TYPE_INSERTION
											);
									if(this.debug_flag) {
										LOG.debug(si.toString());
										}
									breakpoints.add(si);
									}
								if(op.consumesReferenceBases()) {
									ref1+=ce.getLength();
									}
								}
							
							if("1".equals("2")) {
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
			if(!getArchetype().getAttributeAsString(VCFConstants.SVTYPE, "").equals(ctx.getAttributeAsString(VCFConstants.SVTYPE, ""))) {
				return false;
				}
			return true;
			}
		VariantContext make() {
			int start = (int)median(this.variants.stream().mapToDouble(V->V.getStart()));
			int end = (int)median(this.variants.stream().mapToDouble(V->V.getEnd()));
			VariantContextBuilder vcb=new VariantContextBuilder(
					"source",
					this.variants.get(0).getContig(),
					start,
					end,
					this.variants.stream().flatMap(V->V.getAlleles().stream()).collect(Collectors.toSet())
					);
			vcb.attributes(this.variants.get(0).getAttributes());
			vcb.attribute("SVLEN", CoordMath.getLength(start, end));
			vcb.attribute(VCFConstants.END_KEY, end);
			
			
			final List<Genotype> genotypes = variants.
					stream().
					flatMap(V->V.getGenotypes().stream()).
					filter(G->G.isCalled()).
					collect(Collectors.toList());
			
			vcb.attribute(VCFConstants.ALLELE_COUNT_KEY, genotypes.stream().map(G->G.getSampleName()).collect(Collectors.toSet()).size());
			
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
			
			final Path main_reference_path= all_references.get(0);
			final SAMSequenceDictionary main_dict = SequenceDictionaryUtils.extractRequired(main_reference_path);
			final ContigNameConverter main_contig_converter = ContigNameConverter.fromOneDictionary(main_dict);
				
			
			final List<BamInfo> bams = new ArrayList<>();
			for(Path bamPath : IOUtils.unrollPaths(args)) {
				final BamInfo bi = new BamInfo();
				bi.bamPath=bamPath;
				bi.reference = findReferenceForBam(bamPath,all_references);
				bi.median_insert_size = this.user_fixed_median_insert_size;
				if(SamFiles.findIndex(bi.bamPath)==null) {
					LOG.error("cannot find index for "+bamPath);
					return -1;
					}
				try(SamReader sr= bi.open()) {
					if(!sr.hasIndex() || !sr.isQueryable()) {
						LOG.error("cannot find index for "+bamPath);
						return -1;
						}
					final SAMFileHeader header= sr.getFileHeader();
					bi.sample = BAMUtils.getSampleName(header, bamPath);
					}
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
			metaData.add(VCFStandardHeaderLines.getInfoLine(VCFConstants.ALLELE_COUNT_KEY,true));
			metaData.add(VCFStandardHeaderLines.getInfoLine(VCFConstants.ALLELE_NUMBER_KEY,true));
			metaData.add(VCFStandardHeaderLines.getFormatLine(VCFConstants.GENOTYPE_KEY, true));
			metaData.add(VCFStandardHeaderLines.getFormatLine(VCFConstants.DEPTH_KEY, true));
			metaData.add(new VCFInfoHeaderLine("SVLEN", 1, VCFHeaderLineType.Integer, "SV length"));
			metaData.add(new VCFInfoHeaderLine("SVTYPE", 1, VCFHeaderLineType.String, "SV type"));
			
			metaData.add(new VCFFormatHeaderLine("MCI", 1,VCFHeaderLineType.Float,"median coverage in SV."));
			metaData.add(new VCFFormatHeaderLine("MCO", 1,VCFHeaderLineType.Float,"median coverage in the boundaries out of SV."));
			metaData.add(new VCFFormatHeaderLine("NI", 1,VCFHeaderLineType.Integer,"number of pair of reads carrying a strange insert size."));
			metaData.add(new VCFFormatHeaderLine("BK", 1,VCFHeaderLineType.Integer,"number of pair of reads carrying identifying a SV using clipped reads"));
			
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
