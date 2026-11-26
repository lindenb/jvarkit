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
package com.github.lindenb.jvarkit.tools.downsamplebam2cov;

import java.io.File;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;

import com.beust.jcommander.Parameter;
import com.beust.jcommander.ParametersDelegate;
import com.github.lindenb.jvarkit.bio.SequenceDictionaryUtils;
import com.github.lindenb.jvarkit.fastq.FastqPairedWriter;
import com.github.lindenb.jvarkit.fastq.FastqPairedWriterFactory;
import com.github.lindenb.jvarkit.io.IOUtils;
import com.github.lindenb.jvarkit.iterator.EqualIterator;
import com.github.lindenb.jvarkit.iterator.FilterIterator;
import com.github.lindenb.jvarkit.jcommander.Launcher;
import com.github.lindenb.jvarkit.jcommander.Program;
import com.github.lindenb.jvarkit.log.Logger;
import com.github.lindenb.jvarkit.math.DiscreteMedian;
import com.github.lindenb.jvarkit.samtools.BAMUtils;
import com.github.lindenb.jvarkit.util.JVarkitVersion;

import htsjdk.samtools.Cigar;
import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMProgramRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMRecordCoordinateComparator;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.fastq.BasicFastqWriter;
import htsjdk.samtools.fastq.FastqWriter;
import htsjdk.samtools.util.CloseableIterator;

/**
 BEGIN_DOC
 
 This program store an array of N=genome-size bytes. Use the java XmX flag to increase your memory if needed.
 
 
 ```
 samtools collate -f -O in.bam  TMP | java -jar jvarkit.jar downsamplebam2cov -R ref.asta
 ```

  
 END_DOC
 */

@Program(name="downsamplebam2cov",
description="Downsample a bam to a given coverage",
keywords={"sam","bam"},
modificationDate="20261126",
creationDate="20261126"
)
public class DownSampleBamToCoverage extends Launcher {
	private static final Logger LOG = Logger.of(DownSampleBamToCoverage.class);
	@Parameter(names={"-R","--ref"},description=INDEXED_FASTA_REFERENCE_DESCRIPTION,required = true)
	private Path fasta = null;
	@Parameter(names={"--contig-regex"},description="Export only reads mapped on the chromosomes matching that regular expression.")
	private String contigRegex = "(chr)?[0-9]+";
	@Parameter(names={"-c","--coverage"},description="Max coverage")
	private int expect_coverage_int = 1;
	@Parameter(names={"--o","--out"},description=OPT_OUPUT_FILE_OR_STDOUT+". The special path '"+IOUtils.DEV_NULL+"' disable the sam writing")
	private Path output = null;
	@Parameter(names={"--write-depths"},description="write bed with mean and median depths to that file")
	private Path outputBed=null;
	@Parameter(names={"--paired-only"},description="All reads must be in paired-end (discard single end), both reads must be mapped (discard read if mate unmapped)")
	private boolean paired_only_flag = false;
	@Parameter(names={"--keep-duplicates"},description="keep reads with duplicate flags")
	private boolean keep_duplicates = false;
	@Parameter(names={"--keep-failing_quality"},description="keep reads failing vendor quality")
	private boolean keep_fails_vendor_quality_flag = false;
	@Parameter(names={"--remove-discordants"},description="remove paired reads mapping on different chromosomes")
	private boolean remove_discordant_flag = false;
	@Parameter(names={"--mapq"},description="min mapping quality")
	private int min_mapping_quality= 0;
	@Parameter(names={"-R1","--R1"},description="save reads R1 to fastq file. Disabled by default. Use a filename or, '-' or 'stdout'" )
	private String outputFastqR1 = null;
	@Parameter(names={"-R2","--R2"},description="save reads R2 to fastq file. if undefined but R1 define, reads will be saved as interleaved. . Disabled by default.")
	private String outputFastqR2 = null;
	@Parameter(names={"-R0","--R0"},description="save other reads to fastq file. Disabled by default. Use a filename or, '-' or 'stdout'.")
	private String outputFastqR0 = null;
    @ParametersDelegate
    private WritingBamArgs writingBam=new WritingBamArgs();

	

    private boolean testCoverage(final byte[] coverage,final byte maxcov,final SAMRecord rec) {
    	int ref1 = rec.getAlignmentStart();
    	final Cigar cigar = rec.getCigar();
    	for(CigarElement ce: cigar.getCigarElements()) {
    		final CigarOperator op = ce.getOperator();
    		if(op.consumesReferenceBases()) {
    			final int n= ce.getLength();
    			if(op.consumesReadBases()) {
    				for(int i=0;i<n;i++) {
    					final int pos0= (ref1+i-1);
    					if(pos0 <0 || pos0>=coverage.length) continue;
    					if((1+(int)coverage[pos0]) > (int)maxcov) return false;
    					}
    				}
    			ref1+=n;
    			}
    		}
    	return true;
    	}
    private void applyCoverage(final byte[] coverage,final SAMRecord rec) {
    	int ref1 = rec.getAlignmentStart();
    	final Cigar cigar = rec.getCigar();
    	for(CigarElement ce: cigar.getCigarElements()) {
    		final CigarOperator op = ce.getOperator();
    		if(op.consumesReferenceBases()) {
    			final int n= ce.getLength();
    			if(op.consumesReadBases()) {
    				for(int i=0;i<n;i++) {
    					final int pos0= (ref1+i-1);
    					if(pos0 <0 || pos0>=coverage.length) continue;
    					coverage[pos0]++;
    					}
    				}
    			ref1+=n;
    			}
    		}
    	}


    private static boolean isStandout(final String fastq_path) {
    	return fastq_path!=null && (fastq_path.equals("-") || fastq_path.equals("stdout"));
    	}
    
    private boolean acceptRead(final SAMRecord rec) {
		if( rec.getReadUnmappedFlag() ) return false;
		if( rec.isSecondaryOrSupplementary()) return false;
		if (this.paired_only_flag && !rec.getReadPairedFlag()) return false;
		if (!this.keep_duplicates && rec.getDuplicateReadFlag()) return false;
		if (!this.keep_fails_vendor_quality_flag && rec.getReadFailsVendorQualityCheckFlag()) return false;
		if(rec.getMappingQuality() < this.min_mapping_quality) return false;
		return true;
		}
    
	@Override
	public int doWork(final List<String> args) {
		if(expect_coverage_int<1 || expect_coverage_int>= Byte.MAX_VALUE) {
			LOG.error("coverage should be 1<= "+expect_coverage_int+" < "+ Byte.MAX_VALUE+".");
			return -1;
			}
		if( (output==null?1:0) 
			+ (isStandout(outputFastqR1)?1:0)
			+ (isStandout(outputFastqR2)?1:0)
			+ (isStandout(outputFastqR0)?1:0) > 1 ) {
				LOG.error("more than one file is printed to stdout.");
				return -1;
				}
		/** second reader to catch the mate read, only used if input == coordinate */
		final byte coverage = (byte)expect_coverage_int;
		
		FastqPairedWriter fastqPairedWriter=null;
		FastqWriter otherFastqWriter = null;
		try {
			final String input = super.oneFileOrNull(args);
			final SamReaderFactory srf = super.createSamReaderFactory()
					.referenceSequence(fasta);
			
			
			try(SamReader sr1 = srf.open(BAMUtils.newSamInputResource(input==null?"-":input))) {
				final SAMFileHeader header = sr1.getFileHeader();
				final SAMFileHeader.SortOrder sort_order = header.getSortOrder();
				
				switch(sort_order) {
					case unsorted: {
						LOG.info("SAM input is **unsorted**, assuming it's the output of samtools collate");
						break;
						}
					case queryname: {
						break;
						}
					default:
						{
						LOG.error("cannot handle order "+sort_order+". input must be unsorted or query-name");
						return -1;
						}
					}
				final SAMSequenceDictionary dict = SequenceDictionaryUtils.extractRequired(header);
				final byte[][] tid2coverage= new byte[dict.size()][];
				final long[] tid2count= new long[dict.size()];
				boolean got_one_contig=false;
				for(final SAMSequenceRecord ssr: dict.getSequences()) {
					final int tid =  ssr.getSequenceIndex();
					if(!ssr.getContig().matches(this.contigRegex)) {
						tid2coverage[tid]=null;
						continue;
						}
					LOG.info("Allocating "+ssr.getLengthOnReference()+" bytes for "+ssr.getContig());
					tid2coverage[tid]=new byte[ssr.getSequenceLength()];
					Arrays.fill(tid2coverage[tid],(byte)0);
					got_one_contig=true;
					}
				if(!got_one_contig) {
					LOG.error("no contig matching regex" +this.contigRegex+" was found.");
					return -1;
					}
				final SAMRecordCoordinateComparator pair_sorter  = new SAMRecordCoordinateComparator();
				final SAMFileHeader header2 = header.clone();
				final SAMProgramRecord pg= header2.createProgramRecord();
				this.fillSAMProgramRecord(pg);
				JVarkitVersion.getInstance().addMetaData(this, header2);

				
				try(CloseableIterator<SAMRecord> iter0 =sr1.iterator()) {
					 
					try(SAMFileWriter w= this.writingBam.setReferencePath(fasta).openSamWriter(this.output, header2,true)) {
						
						/* open paired en writer */
						if(outputFastqR1==null) {
							fastqPairedWriter=null;
							}
						else if(isStandout(outputFastqR1)) {
							if(!(isStandout(outputFastqR2) || outputFastqR2==null)) {
								LOG.error("R2 cannot be stdout or null");
								return -1;
								}
							fastqPairedWriter = new FastqPairedWriterFactory().open(stdout());
							}
						else
							{
							fastqPairedWriter = new FastqPairedWriterFactory().open(
								Paths.get(outputFastqR1),
								(outputFastqR2==null?null:Paths.get(outputFastqR2))
								);
							}
						/* open single end writer */
						if(outputFastqR0==null) {
							otherFastqWriter = null;
						} else if(isStandout(outputFastqR0)) {
							otherFastqWriter = new BasicFastqWriter(stdout());
							}
						else
							{
							otherFastqWriter = new BasicFastqWriter(new File(outputFastqR0));
							}
						try(FilterIterator<SAMRecord> iter1 = new FilterIterator<SAMRecord>(iter0, REC->acceptRead(REC))) {
							try(EqualIterator<SAMRecord> eq=new EqualIterator<SAMRecord>(iter1, (A,B)->A.getReadName().equals(B.getReadName()))) {
								while(eq.hasNext()) {
									final List<SAMRecord> array = eq.next();
									int x=0;
									boolean found_paired=false;
									boolean found_unpaired=false;
									while(x< array.size()) {
										final SAMRecord rec = array.get(x);
										if(tid2coverage[rec.getReferenceIndex()]==null) {
											array.remove(x);
											continue;
											}
										else if(!testCoverage(tid2coverage[rec.getReferenceIndex()], coverage, rec)) {
											array.remove(x);
											continue;
											}
										
										if(rec.getReadPairedFlag())  {
											found_paired = true;
											}
										else
											{
											found_unpaired = true;
											}
										x++;
										}
									
									
									// fix any bug ? duplicate reads error
									x=0;
									while(x+1 < array.size()) {
										final SAMRecord rec = array.get(x);
										if(rec.equals(array.get(x+1))) {
											array.remove(x+1);
											}
										else
											{
											x++;
											}
										}
									
									if(array.isEmpty()) continue;
									if(found_paired && found_unpaired) {
										LOG.error("mix of paired/unpaired ? "+array);
										continue;
										}
									
									
									if(found_paired && array.size()==2) {
										if(!BAMUtils.isReadAndHisMate(array.get(0), array.get(1))) {
											LOG.error("Strange Paired "+array);
											continue;
											}
										if(remove_discordant_flag && !array.get(0).getReferenceIndex().equals(array.get(1).getReferenceIndex())) {
											continue;
											}
										}
									
									if(found_unpaired && array.size()!=1) {
										LOG.error("Strange Single "+array);
										continue;
										}
									
									Collections.sort(array,pair_sorter);
									
									if(found_paired && fastqPairedWriter!=null && array.size()==2) {
										if(array.get(0).getFirstOfPairFlag()) {
											fastqPairedWriter.writeSAM(array.get(0),array.get(1));
											}
										else
											{
											fastqPairedWriter.writeSAM(array.get(1),array.get(0));
											}
										}
									
									if(!found_paired && otherFastqWriter!=null)
										{
										for(SAMRecord rec:array) {
											otherFastqWriter.write(BAMUtils.samToFastq(rec));
											}
										}
									
									if((found_paired && array.size()==2) || (found_unpaired && array.size()==1)) {
										for(SAMRecord rec: array) {
											final int tid = rec.getReferenceIndex();
											applyCoverage(tid2coverage[tid], rec);
											w.addAlignment(rec);
											tid2count[tid]++;
											}
										}
									} /** end while eq */
								}
							}
						}/* end sam writer */
					} /* end iterator */
				if(fastqPairedWriter!=null) {
					fastqPairedWriter.close();
					fastqPairedWriter=null;
					}
				if(otherFastqWriter!=null) {
					otherFastqWriter.close();
					otherFastqWriter=null;
					}
				
				/* save mean/median coverage */
				if(this.outputBed!=null) {
					try(PrintWriter out = super.openPathOrStdoutAsPrintWriter(this.outputBed)) {
						out.println("#chrom\tstart\tend\tunmapped.bases\tmean.cov\tmedian.cov\tn.reads");
							for(final SAMSequenceRecord ssr: dict.getSequences()) {
								final int tid =  ssr.getSequenceIndex();
								if(tid2coverage[tid]==null) continue;
								out.print(ssr.getContig());
								out.print("\t0\t");
								out.print(ssr.getLengthOnReference());
								out.print("\t");
								final byte[] cov = tid2coverage[tid];
								long sum=0L;
								int zero = 0;
								final DiscreteMedian<Integer> median=new DiscreteMedian<Integer>();
								for(int x=0;x< cov.length;++x) {
									if(cov[x]==0) ++zero;
									sum+=(cov[x]);
									median.add((int)cov[x]);
									}
								out.print(zero);
								out.print("\t");
								out.print(String.valueOf(sum/(double)cov.length));
								out.print("\t");
								out.print(String.valueOf(median.getMedian().getAsDouble()));
								out.print("\t");
								out.print(String.valueOf(tid2count[tid]));
								out.println();
							}
						}
					}
				
				}
			
			return 0;
		} catch(Throwable err) {
			LOG.error(err);
			return -1;
			}
		finally {
			if(fastqPairedWriter!=null)  try {fastqPairedWriter.close();} catch(IOException err) {}
			if(otherFastqWriter!=null)  try { otherFastqWriter.close(); } catch(Throwable err) {}
		}
	}
	
	
	public static void main(String[] args) {
		new DownSampleBamToCoverage().instanceMainWithExit(args);

	}

}
