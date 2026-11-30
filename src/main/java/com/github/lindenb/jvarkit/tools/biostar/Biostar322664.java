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
package com.github.lindenb.jvarkit.tools.biostar;

import java.io.IOException;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Collections;
import java.util.HashSet;
import java.util.Iterator;
import java.util.List;
import java.util.Set;
import java.util.stream.Collectors;

import com.beust.jcommander.Parameter;
import com.beust.jcommander.ParametersDelegate;
import com.github.lindenb.jvarkit.bio.SequenceDictionaryUtils;
import com.github.lindenb.jvarkit.iterator.EqualIterator;
import com.github.lindenb.jvarkit.jcommander.Launcher;
import com.github.lindenb.jvarkit.jcommander.Program;
import com.github.lindenb.jvarkit.lang.JvarkitException;
import com.github.lindenb.jvarkit.log.Logger;
import com.github.lindenb.jvarkit.variant.vcf.VCFReaderFactory;

import htsjdk.samtools.Cigar;
import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SamInputResource;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.util.AbstractIterator;
import htsjdk.samtools.util.CloseableIterator;
import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.IntervalTreeMap;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import htsjdk.variant.vcf.VCFReader;

/** 

BEGIN_DOC

## Input

  * BAM : MUST be sorted using Picard SortSam (see https://github.com/samtools/hts-specs/issues/5 ). Update 20250313 : the output of 'samtools collate' should be ok too , as well as 'samtools sort -n '(not tested)
  * VCF : only SNP are considered. Genotypes are ignored (all ALT alleles are observed regardless of the sample/genotype )

##Example

```
$ java -jar picard.jar SortSam I=src/test/resources/S1.bam O=query.bam SO=queryname
$ java -jar dist/biostar322664.jar -V src/test/resources/S1.vcf.gz query.bam  


RF02_358_926_2:0:0_2:1:0_83	83	RF02	857	60	70M	=	358	-569	GACGTGAACTATATAATTAAAATGGACAGAAATCTGCCATCAACAGCTAGATATATAAGACCTAATTTAC	2222222222222222222222222222222222222222222222222222222222222222222222	RG:Z:S1	NM:i:3	AS:i:55	XS:i:0
RF02_362_917_2:0:0_2:1:0_6f	147	RF02	848	60	70M	=	362	-556	ATAAGGAATCACGTTAACTATATACTTAAAATGGACTGAAATCTGCCATCAACAGCTAGATATATAAGAC	2222222222222222222222222222222222222222222222222222222222222222222222	RG:Z:S1	NM:i:3	AS:i:55	XS:i:0
(...)
```

```
$ java -jar dist/biostar322664.jar -nm  -index -V src/test/resources/S1.vcf.gz src/test/resources/S1.bam 
(...)
RF02_827_1385_4:1:0_2:0:0_3f    163     RF02    827     60      70M     =       1316    559     ATCAATTACATTCCTGAAAGGATAAGGAATGAGGTTAACTATCTACTTAAAATGGACAGAAATCTGCCAA  2222222222222222222222222222222222222222222222222222222222222222222222  RG:Z:S1 NM:i:5  AS:i:53XS:i:0
RF02_827_1292_4:0:0_1:0:0_50    163     RF02    827     60      70M     =       1223    466     TTCAATTACATTCCTGCAAGGATAAGGAATGCCGTTAACTATATACTTAATAAGGACAGAAATCTGGCAT  2222222222222222222222222222222222222222222222222222222222222222222222  RG:Z:S1 NM:i:4  AS:i:51XS:i:0
(...)
```

## Cited in

 *  In vivo lineage tracing across human tissues using methylation barcodes in the protocadherin gene cluster Samuel F. Hackett, Christopher T. Boniface, Adriana V.A. Fonseca, Akemi D. Ramos-Yamasaki, Caroline Watson, Hannah M. L. Bazin, Amanda Tan, Henson Lee Yu, Lars L. P. Hanssen, Harveer Dev, Sophia Apostolidou, Aleksandra Gentry-Maharaj, Sadik Esener, Usha Menon, Jamie Blundell bioRxiv 2026.02.23.707349; doi: https://doi.org/10.64898/2026.02.23.707349


END_DOC

*/

@Program(name="biostar322664",
	description="Extract PE Reads (with their mates) supporting variants in vcf file",
	keywords= {"sam","bam","cram","vcf"},
	biostars=322664,
	jvarkit_amalgamion =  true,
	creationDate = "20180625",
	modificationDate = "20250313",
	menu="Biostars"
	)
public class Biostar322664 extends Launcher
	{
	private static final Logger LOG = Logger.of(Biostar322664.class);
	@Parameter(names={"-o","--output"},description=OPT_OUPUT_FILE_OR_STDOUT)
	private Path outputFile = null;
	@Parameter(names={"-R","--reference"},description=CRAM_INDEXED_REFENCE)
	private Path fasta = null;
	@Parameter(names={"-V","--variant"},description="Variant VCF file. This tool **doesn't work** with INDEL/SV.",required=true)
	private Path vcfFile = null;
	@Parameter(names={"-nm","--no-mate"},description="Disable the 'mate' function. BAM is not expected to be sorted with picard , the bam can be sorted on coordinate, but mate will not be found/written.")
	private boolean input_is_not_sorted_on_queryname = false;
	@Parameter(names={"-index","--index"},description="Use the VCF input to query the BAM using bai index. Faster for large bam + small VCF. Require option `--no-mate` and the bam file to be indexed. ")
	private boolean use_bam_index = false;
	@Parameter(names={"-x","-X"},description="If defined, add the variant(s) information in a 'X' metadata. One character only.")
	private String meta_tag_str = null;
	@Parameter(names={"-all","--all"},description="used in complement of option -X . Will output any SamRecord, but some reads will carrying the information about the variant in a 'Xx' attribute.")
	private boolean output_all = false;
	@Parameter(names={"-pair","--pair","--both"},description="pair mode: the paired read and each read of the pair (R1 and R2) must  BOTH carry at least one variant")
	private boolean both_pair_mode = false;

	
	@ParametersDelegate
	private com.github.lindenb.jvarkit.samtools.WritingBamArgs writingBamArgs=new com.github.lindenb.jvarkit.samtools.WritingBamArgs();

	
	
	@Override
	public int doWork(final List<String> args) {
		if(this.use_bam_index && !this.input_is_not_sorted_on_queryname)
			{
			LOG.error("Cannot use option -index without option -nm");
			return -1;
			}
		if(this.both_pair_mode && this.input_is_not_sorted_on_queryname) {
			LOG.error("Cannot use option -and without sorting on queryname");
			return -1;
			}
		/* will be used as a SAMRecord attribute 'X'+meta_char containing the data about the variants */
		final char meta_char;
		if(this.meta_tag_str!=null) {
			if(this.meta_tag_str.length()!=1) {
				LOG.error("Meta tag should be only one character, got "+meta_tag_str);
				return -1;			
				}
			meta_char = this.meta_tag_str.charAt(0);
		} else
			{
			meta_char='\0';
			}
		
		if(this.output_all && meta_char=='\0') {
			LOG.error("Cannot output all if not meta char -X defined");
			return -1;
		}
		
		final IntervalTreeMap<VariantContext> variantMap=new IntervalTreeMap<>();
		try {
			LOG.info("reading VCF "+this.vcfFile+" in memory...");
			try(VCFReader vcfFileReader = VCFReaderFactory.makeDefault().open(this.vcfFile, false)) {
				try (CloseableIterator<VariantContext> viter= vcfFileReader.iterator()) {
					viter.stream().
						filter(V->V.isVariant() && V.getReference().length()==1 && V.getAlternateAlleles().stream().anyMatch(A->A.length()==1)).
						map(V->new VariantContextBuilder(V).attributes(Collections.emptyMap()).noID().unfiltered().noGenotypes().make()).
						forEach(V->variantMap.put(new Interval(V.getContig(), V.getStart(), V.getEnd()),V));
					}
				}
			final String input = oneFileOrNull(args);
			final SamReaderFactory srf = super.createSamReaderFactory();
			if(this.fasta!=null) srf.referenceSequence(this.fasta);
			try(SamReader samReader =srf.open(input==null?SamInputResource.of(stdin()):SamInputResource.of(Paths.get(input)))) {
				final SAMFileHeader header = samReader.getFileHeader();
				if(!this.input_is_not_sorted_on_queryname &&
					header.getSortOrder()==SAMFileHeader.SortOrder.coordinate) {
					LOG.error("Expected SAM input to be sorted on "+SAMFileHeader.SortOrder.queryname+" but got "+header.getSortOrder() +
							" See the options to work without 'mate'.");
					return -1;
					}
				try(SAMFileWriter samFileWriter = this.writingBamArgs.openSamWriter(this.outputFile, header, true) ) {
					final CloseableIterator<SAMRecord> iter ;
					if(!use_bam_index) {
						iter = samReader.iterator();
						}
					else
						{
						final SAMSequenceDictionary dict = SequenceDictionaryUtils.extractRequired(header);
						final List<QueryInterval> intervals = new ArrayList<>();
						for(final VariantContext ctx:variantMap.values())
							{
							final int tid = dict.getSequenceIndex(ctx.getContig());
							if(tid<0)  throw new JvarkitException.ContigNotFoundInDictionary(ctx.getContig(), dict);
							intervals.add(new QueryInterval(tid, ctx.getStart(), ctx.getEnd()));
							}
						QueryInterval intervalArray[] = intervals.toArray(new QueryInterval[intervals.size()]);
						intervalArray = QueryInterval.optimizeIntervals(intervalArray);
						iter = samReader.query(intervalArray, false);
						}
					
					
					Iterator<List<SAMRecord>> eq_range = null;
					if(this.input_is_not_sorted_on_queryname)
						{
						eq_range = new AbstractIterator<List<SAMRecord>>()
							{
							@Override
							protected List<SAMRecord> advance()
								{
								return iter.hasNext()?Collections.singletonList(iter.next()):null;
								}
							};
						}
					else
						{
						eq_range = new EqualIterator<>(iter,(R1,R2)->R1.getReadName().equals(R2.getReadName()));
						}
					while(eq_range.hasNext()) {
						final List<SAMRecord> array = eq_range.next();
						final boolean carry_variant[]=new boolean[array.size()];
						Arrays.fill(carry_variant, false);
						
						for(int record_index=0;record_index < array.size();++record_index) {
							final SAMRecord rec= array.get(record_index);
							//final boolean debug = rec.getReadName().equals("SRR5229653.1238236");
							//if(debug==true) LOG.info("got read! "+rec+" array.size="+array.size());
							if(rec.getReadUnmappedFlag()) {
								continue;
							}
							
							final Set<String> meta_attribute = (meta_char=='\0'?null:new HashSet<>());
							final Collection<VariantContext> variants = variantMap.getOverlapping(rec);
							if(variants.isEmpty()) {
								continue;
							}
							
							final Cigar cigar=rec.getCigar();
							if(cigar==null || cigar.isEmpty()) continue;
							
							final byte bases[] = rec.getReadBases();
							if(bases==null || bases.length==0 || bases==SAMRecord.NULL_SEQUENCE) continue;
							
							for(final VariantContext ctx:variants) {
								if(ctx.getReference().length()!=1) continue;
								for(final Allele alt:ctx.getAlternateAlleles()) {
									if(alt.isNoCall() || alt.isSymbolic()) continue;
									if(alt.length()!=1) continue;
									final char altbase= (char)Character.toUpperCase(alt.getBases()[0]);
									int ref1 =rec.getUnclippedStart();
									int readpos = 0;
									
									for(final CigarElement ce:cigar) {
										if(ref1> ctx.getEnd()) {
											break;
										}
										final CigarOperator op =ce.getOperator();
										switch(op) {
										case P:break;
										case S: 
											{
											readpos+=ce.getLength();
											ref1+=ce.getLength();
											break;
											}
										case H:
											{
											ref1+=ce.getLength();
											break;
											}
										case I: readpos+=ce.getLength();break;
										case D:case N: ref1+=ce.getLength();break;
										case M:case EQ: case X: 
											{
											for(int x=0;x< ce.getLength();++x)
												{
												final int rp2 = readpos+x;
												if(rp2>=0 && rp2<bases.length && ref1+x==ctx.getStart())
													{
													final char readbase = Character.toUpperCase((char)bases[rp2]);
													
													if(readbase==altbase)
														{
														//if(debug) LOG.debug(rec.getReadName()+" read["+rp2+"]="+readbase+" ref["+ctx.getStart()+"]="+altbase);
														carry_variant[record_index]=true;
														if(meta_attribute!=null) {
															meta_attribute.add(ctx.getContig()+"|"+ctx.getStart()+"|"+ctx.getReference().getDisplayString()+"|"+ctx.getAlternateAlleles().stream().filter(A->A.length()==1).map(A->A.getDisplayString()).collect(Collectors.joining(",")));
															}
														break;
														}
													}
												}
											readpos+=ce.getLength();
											ref1+=ce.getLength();
											break;
											}
										default: throw new IllegalStateException("bad cigar operator "+op);
										}
									}
								}//end of cigar loop					
							if(meta_attribute!=null && !meta_attribute.isEmpty()) {
								rec.setAttribute("X"+meta_char, String.join(";",meta_attribute));
								}
							} // end of loop over variants
						}// end of for(Samrecord in array)
						
						boolean any_match=false;
						for(boolean m: carry_variant) {
							if(m) {
								any_match=true;
								break;
							}
						}
						
						if(any_match && this.both_pair_mode)  {
							any_match = false;//reset
							for(int x=0;x+1< array.size() && !any_match;++x) {
								if(!carry_variant[x]) continue;
								final SAMRecord r1 = array.get(x);
								if(!r1.getReadPairedFlag()) continue;
								for(int y=x+1;y< array.size() && !any_match;++y) {
									if(!carry_variant[y]) continue;
									// check r2 is mate of r1
									final SAMRecord r2 = array.get(x);
									if(!r2.getReadPairedFlag()) continue;
									if(r1.getFirstOfPairFlag()&& r2.getFirstOfPairFlag()) continue;
									if(!r1.getFirstOfPairFlag()&& !r2.getFirstOfPairFlag()) continue;
									if(r1.getAlignmentStart()!=r2.getMateAlignmentStart()) continue;
									if(r2.getAlignmentStart()!=r1.getMateAlignmentStart()) continue;
									if(!r1.getReferenceName().equals(r2.getMateReferenceName())) continue;
									any_match = true;
								}
							}
						}
						
						
						
						if(any_match || this.output_all) {
							for(final SAMRecord rec:array) samFileWriter.addAlignment(rec);
							}
						}
					
					if(eq_range instanceof EqualIterator) {
						EqualIterator.class.cast(eq_range).close();
						}
		 			iter.close();
					}
				}
			return 0;
			}
		catch(final Throwable err) {
			LOG.error(err);
			return -1;
		} finally
			{
			}
	}
		
	
	public static void main(final String[] args) throws IOException
		{
		new Biostar322664().instanceMainWithExit(args);
		}
		

	}
