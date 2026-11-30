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
import com.github.lindenb.jvarkit.fastq.FastqUtils;
import com.github.lindenb.jvarkit.io.IOUtils;
import com.github.lindenb.jvarkit.iterator.EqualIterator;
import com.github.lindenb.jvarkit.iterator.FilterIterator;
import com.github.lindenb.jvarkit.jcommander.Launcher;
import com.github.lindenb.jvarkit.jcommander.Program;
import com.github.lindenb.jvarkit.log.Logger;
import com.github.lindenb.jvarkit.math.DiscreteMedian;
import com.github.lindenb.jvarkit.math.MinMaxInteger;
import com.github.lindenb.jvarkit.samtools.BAMUtils;
import com.github.lindenb.jvarkit.util.JVarkitVersion;

import htsjdk.samtools.AlignmentBlock;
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
import htsjdk.samtools.util.CoordMath;

/**
 BEGIN_DOC
 
 This program store an array of N=genome-size bytes. Use the java XmX flag to increase your memory if needed.
 
 
 ```
 samtools collate -f -O in.bam  TMP | java -jar jvarkit.jar downsamplebam2cov -R ref.asta
 ```

  
 # See also
 
   * [[Biostar154220]]
  
 END_DOC
 */

@Program(name="downsamplebam2cov",
description="Downsample/CAP a bam to a given coverage",
keywords={"sam","bam"},
modificationDate="20261126",
creationDate="20261128",
jvarkit_amalgamion = true
)
public class DownSampleBamToCoverage extends Launcher {
	private static final Logger LOG = Logger.of(DownSampleBamToCoverage.class);
	@Parameter(names={"-R","--ref"},description=CRAM_INDEXED_REFENCE,required = false)
	private Path fasta = null;
	@Parameter(names={"--contig-regex"},description="Export only reads mapped on the chromosomes matching that regular expression.")
	private String contigRegex = "(chr)?[0-9]+";
	@Parameter(names={"-n","-c","--coverage"},description="Max coverage")
	private int expect_coverage_int = 1;
	@Parameter(names={"-o","--out"},description=OPT_OUPUT_FILE_OR_STDOUT+". The special path '"+IOUtils.DEV_NULL+"' disable the sam writing")
	private Path output = null;
	@Parameter(names={"--write-depths"},description="write bed with mean and median depths to that file")
	private Path outputBed=null;
	@Parameter(names={"--paired-only"},description="All reads must be in paired-end (discard single end), both reads must be mapped (discard read if mate unmapped)")
	private boolean paired_only_flag = false;
	@Parameter(names={"--keep-duplicates"},description="keep reads with duplicate flags")
	private boolean keep_duplicates = false;
	@Parameter(names={"--keep-orphan"},description="keep reads where mate was lost")
	private boolean keep_orphan_flag = false;
	@Parameter(names={"--keep-failing_quality"},description="keep reads failing vendor quality")
	private boolean keep_fails_vendor_quality_flag = false;
	@Parameter(names={"--remove-discordants"},description="remove paired reads mapping on different chromosomes")
	private boolean remove_discordant_chromosome_flag = false;
	@Parameter(names={"-Q","--mapq"},description="min mapping quality")
	private int min_mapping_quality= 0;
	@Parameter(names={"-R1","--R1"},description="save reads R1 to fastq file. Disabled by default. Use a filename or, '-' or 'stdout'" )
	private String outputFastqR1 = null;
	@Parameter(names={"-R2","--R2"},description="save reads R2 to fastq file. if undefined but if R1 is defined, reads will be saved as interleaved. . Disabled by default.")
	private String outputFastqR2 = null;
	@Parameter(names={"-R0","--R0"},description="save other reads to fastq file. Disabled by default. Use a filename or, '-' or 'stdout'.")
	private String outputFastqR0 = null;
	@Parameter(names={"--ubam","--ucram","--make-unmapped"},description="Make the reads unmapped.")
	private boolean make_unmapped = false;
	@Parameter(names={"--debug"},description="debug",hidden = true)
	private boolean debug_flag = false;
	@Parameter(names={"--disable-overlap-detection"},description="disable paired read overlap detection")
	private boolean disable_read_overlap_detection = false;
    @ParametersDelegate
    private com.github.lindenb.jvarkit.samtools.WritingBamArgs writingBam=new com.github.lindenb.jvarkit.samtools.WritingBamArgs();

    
    private int nonOverlapingEndExclusive(final SAMRecord rec) {
    	if(disable_read_overlap_detection) {
    		return rec.getAlignmentEnd()+1;
    		}
    	else
    		{
    		return  BAMUtils.getNonOverlapingEndExclusive(rec);
    		}
    	}
    
    private boolean testCoverage(final byte[] coverage,final byte maxcov,final SAMRecord rec) {
    	final int max_end = nonOverlapingEndExclusive(rec);
    	for(AlignmentBlock ab: rec.getAlignmentBlocks()) {
			for(int i=0;i<ab.getLength();i++) {
				final int pos1= ab.getReferenceStart() +i;
				if(pos1 <1 ) continue;
				if(pos1>= max_end || (pos1-1)>= coverage.length) break;
				if((1+(int)coverage[pos1-1]) > (int)maxcov) return false;
				}
    		}
    	return true;
    	}

    private void applyCoverage(final byte[] coverage,final SAMRecord rec) {
    	final int max_end = nonOverlapingEndExclusive(rec);
    	for(AlignmentBlock ab: rec.getAlignmentBlocks()) {
			for(int i=0;i<ab.getLength();i++) {
				final int pos1= ab.getReferenceStart() +i;
				if(pos1 <1 ) continue;
				if(pos1>= max_end || (pos1-1)>= coverage.length) break;
	    		coverage[pos1-1]++;
				}
			}
    	}


    @SuppressWarnings("unused")
	private void checkCoverage(final byte[] coverage,final byte maxcov,final SAMRecord rec) {
    	final int max_end = nonOverlapingEndExclusive(rec);
    	for(AlignmentBlock ab: rec.getAlignmentBlocks()) {
			for(int i=0;i<ab.getLength();i++) {
				final int pos1= ab.getReferenceStart() +i;
				if(pos1 <1 ) continue;
				if(pos1>= max_end || (pos1-1)>= coverage.length) break;
	    		if((int)coverage[pos1-1]> (int)maxcov) {
	    			final StringBuilder sb=new StringBuilder();
	    			sb.append("at "+rec.getContig()+":"+pos1+"="+coverage[pos1-1]);
	    			for(AlignmentBlock ab2: rec.getAlignmentBlocks()) {
		    			sb.append("\n\t"+rec.getContig()+":"+ab2.getReferenceStart()+"-"+CoordMath.getEnd(ab2.getReadStart(), ab2.getLength())+" "+BAMUtils.toString(rec));
	    				}
	    			throw new IllegalArgumentException(sb.toString());
	    			}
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
		if(rec.getReadPairedFlag()) {
			if(!keep_orphan_flag && rec.getMateUnmappedFlag()) return false;
			if(remove_discordant_chromosome_flag &&
					!rec.getMateUnmappedFlag() &&
					!rec.getReferenceIndex().equals(rec.getMateReferenceIndex())) return false;
			}
		return true;
		}
    
    private SAMRecord unmap(final SAMRecord rec) {
    	if(this.make_unmapped) {
    		return BAMUtils.createUnmappedRead(rec);
    		}
    	return rec;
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
		final byte max_coverage = (byte)expect_coverage_int;
		
		final FastqPairedWriter fastqPairedWriter;
		final FastqWriter otherFastqWriter;
		try {
			final String input = super.oneFileOrNull(args);
			final SamReaderFactory srf = super.createSamReaderFactory()
					.referenceSequence(this.fasta);
			
			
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
				for(final SAMSequenceRecord ssr: dict.getSequences()) {
					final int tid =  ssr.getSequenceIndex();
					if(!ssr.getContig().matches(this.contigRegex)) {
						tid2coverage[tid]=null;
						continue;
						}
					LOG.info("Allocating "+ssr.getLengthOnReference()+" bytes for "+ssr.getContig()+ " Total:"+(Arrays.stream(tid2coverage).filter(A->A!=null).mapToLong(A->A.length).sum()+ssr.getLengthOnReference())+" bytes");
					tid2coverage[tid]=new byte[ssr.getSequenceLength()];
					Arrays.fill(tid2coverage[tid],(byte)0);
					}
				if(Arrays.stream(tid2coverage).filter(A->A!=null).mapToLong(A->A.length).sum() <=0L) {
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
							fastqPairedWriter= FastqPairedWriterFactory.createNullWriter();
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
							otherFastqWriter = FastqUtils.createEmptyFastqWriter();
						} else if(isStandout(outputFastqR0)) {
							otherFastqWriter = new BasicFastqWriter(stdout());
							}
						else
							{
							final File fastq_filename = new File(outputFastqR0);
							FastqUtils.validateFastqFilename(fastq_filename);
							otherFastqWriter = new BasicFastqWriter(fastq_filename);
							}
						try(FilterIterator<SAMRecord> iter1 = new FilterIterator<SAMRecord>(iter0, REC->{
								if(!acceptRead(REC)) return false;
								if(tid2coverage[REC.getReferenceIndex()]==null) return false;
								/* not here, might be affected by the stack of the EqualIterator below
								if(!testCoverage(tid2coverage[REC.getReferenceIndex()], max_coverage, REC)) {
									return false;
									}*/
								return true;
								})) {
							try(EqualIterator<SAMRecord> eq=new EqualIterator<SAMRecord>(iter1, (A,B)->A.getReadName().equals(B.getReadName()))) {
								while(eq.hasNext()) {
									final List<SAMRecord> array = eq.next();
									
									int x=0;
									while(x< array.size()) {
										final SAMRecord rec = array.get(x);
										if(!testCoverage(tid2coverage[rec.getReferenceIndex()], max_coverage, rec)) {
											array.remove(x);
											}
										else
											{
											x++;
											}
										}
									
									
									// remove any strange read ?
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
									
								
									
									
									Collections.sort(array,pair_sorter);
									
									if(array.get(0).getReadPairedFlag()) {
										if(array.size()==2 &&
											BAMUtils.isReadAndHisMate(array.get(0), array.get(1))
											) {
											final SAMRecord rec1;
											final SAMRecord rec2;
											if(array.get(0).getFirstOfPairFlag()) {
												rec1 = array.get(0);
												rec2 = array.get(1);
												}
											else
												{
												rec1 = array.get(1);
												rec2 = array.get(0);
												}
												
											fastqPairedWriter.writeSAM(rec1,rec2);
											
											for(SAMRecord rec:array) {
												final int tid= rec.getReferenceIndex();
												
												applyCoverage(tid2coverage[tid], rec);
												
												tid2count[tid]++;
												}
											w.addAlignment(unmap(rec1));
											w.addAlignment(unmap(rec2));
											array.clear(); // DELETE ARRAY
											}
										else if(!this.keep_orphan_flag) {
											array.clear(); // DELETE ARRAY
											}
										}
									
									// save remaining
									for(SAMRecord rec: array) {
										final int tid = rec.getReferenceIndex();
										if(!testCoverage(tid2coverage[tid], max_coverage, rec)) continue;
										
										otherFastqWriter.write(BAMUtils.samToFastq(rec));

										applyCoverage(tid2coverage[tid], rec);
										
										tid2count[tid]++;
										w.addAlignment(unmap(rec));
										}
										
									} /** end while eq */
								}
							}
						}/* end sam writer */
					} /* end iterator */
				fastqPairedWriter.close();
				otherFastqWriter.close();
				
				/* save mean/median coverage */
				if(this.outputBed!=null) {
					try(PrintWriter out = super.openPathOrStdoutAsPrintWriter(this.outputBed)) {
						out.println("#chrom\tstart\tend\tunmapped.bases\tmin.cov\tmax.cov\tmean.cov\tmedian.cov\tn.reads");
							for(final SAMSequenceRecord ssr: dict.getSequences()) {
								final int tid =  ssr.getSequenceIndex();
								if(tid2coverage[tid]==null) continue;
								final MinMaxInteger minmax=new MinMaxInteger();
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
									minmax.accept(cov[x]);
									}
								out.print(zero);
								out.print("\t");
								out.print(minmax.getMinAsInt());
								out.print("\t");
								out.print(minmax.getMaxAsInt());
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
		
	}
	
	
	public static void main(String[] args) {
		new DownSampleBamToCoverage().instanceMainWithExit(args);

	}

}
