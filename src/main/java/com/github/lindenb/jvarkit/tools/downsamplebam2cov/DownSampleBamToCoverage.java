package com.github.lindenb.jvarkit.tools.downsamplebam2cov;

import java.io.File;
import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;

import com.beust.jcommander.Parameter;
import com.beust.jcommander.ParametersDelegate;
import com.github.lindenb.jvarkit.bio.SequenceDictionaryUtils;
import com.github.lindenb.jvarkit.fastq.FastqPairedReaderFactory;
import com.github.lindenb.jvarkit.fastq.FastqPairedWriter;
import com.github.lindenb.jvarkit.fastq.FastqPairedWriterFactory;
import com.github.lindenb.jvarkit.jcommander.Launcher;
import com.github.lindenb.jvarkit.log.Logger;
import com.github.lindenb.jvarkit.samtools.BAMUtils;
import com.github.lindenb.jvarkit.util.JVarkitVersion;

import htsjdk.samtools.Cigar;
import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.SAMTag;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.TextCigarCodec;
import htsjdk.samtools.fastq.FastqWriter;
import htsjdk.samtools.util.CloseableIterator;


public class DownSampleBamToCoverage extends Launcher {
	private static final Logger LOG = Logger.of(DownSampleBamToCoverage.class);
	@Parameter(names={"-R","--ref"},description=INDEXED_FASTA_REFERENCE_DESCRIPTION,required = true)
	private Path fasta = null;
	@Parameter(names={"--contig-regex"},description="Export only reads mapped on the chromosomes matching that regular expression.")
	private String contigRegex = "(chr)?[0-9]+";
	@Parameter(names={"--coverage"},description="Max coverage")
	private int expect_coverage_int = 1;
	@Parameter(names={"--o","--out"},description=OPT_OUPUT_FILE_OR_STDOUT)
	private Path output = null;

    @ParametersDelegate
    private WritingBamArgs writingBam=new WritingBamArgs();

	

    private boolean testCoverage(byte[] coverage,byte maxcov,int ref1,Cigar cigar) {
    	for(CigarElement ce: cigar.getCigarElements()) {
    		final CigarOperator op = ce.getOperator();
    		if(op.consumesReferenceBases()) {
    			final int n= ce.getLength();
    			if(op.consumesReadBases()) {
    				for(int i=0;i<n;i++) {
    					final int pos0= (ref1+i-1);
    					if(pos0 <0 || pos0>=coverage.length) continue;
    					if(((int)coverage[pos0]) > (int)maxcov) return false;
    					}
    				}
    			ref1+=n;
    			}
    		}
    	return true;
    	}
    private void applyCoverage(byte[] coverage,int ref1,Cigar cigar) {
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
	@Override
	public int doWork(List<String> args) {
		if(expect_coverage_int<1 || expect_coverage_int>= Byte.MAX_VALUE) {
			LOG.error("coverage should be 1<= "+expect_coverage_int+" < "+ Byte.MAX_VALUE);
			return -1;
			}
		
		final byte coverage = (byte)expect_coverage_int;
		try {
			final String input = super.oneAndOnlyOneFile(args);
			final SamReaderFactory srf = super.createSamReaderFactory();
			srf.referenceSequence(fasta);
			try(SamReader sr1 = srf.open(BAMUtils.newSamInputResource(input))) {
				final SAMFileHeader header = sr1.getFileHeader();
				final SAMSequenceDictionary dict = SequenceDictionaryUtils.extractRequired(header);
				final byte[][] tid2coverage= new byte[dict.size()][];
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
				
				final SAMFileHeader header2 = header.clone();
				JVarkitVersion.getInstance().addMetaData(this, header2);
				
				try(SamReader sr2 = srf.open(BAMUtils.newSamInputResource(input))) {
					try(CloseableIterator<SAMRecord> iter=sr1.iterator()) {
						try(SAMFileWriter w= this.writingBam.setReferencePath(fasta).openSamWriter(this.output, header2,true)) {
							while(iter.hasNext()) {
								final SAMRecord rec = iter.next();
								if(rec.getReadUnmappedFlag()) continue;
								if(rec.isSecondaryOrSupplementary()) continue;
								if(tid2coverage[rec.getReferenceIndex()]==null) continue;
								if(!testCoverage(tid2coverage[rec.getReferenceIndex()], coverage, rec.getAlignmentStart(), rec.getCigar())) {
									continue;
									}
								if(rec.getReadPairedFlag()) {
									if(rec.getMateUnmappedFlag()) continue;
									if(tid2coverage[rec.getMateReferenceIndex()]==null) continue;
									Cigar mateCigar;
									final int mate_align_start;
									if(rec.hasAttribute(SAMTag.MC)) {
										final String mate_cigar_str = (String)rec.getAttribute(SAMTag.MC);
										mateCigar = TextCigarCodec.decode(mate_cigar_str);
										mate_align_start = rec.getMateAlignmentStart();
										}
									else
										{
										final SAMRecord mate_rec= sr2.queryMate(rec);
										if(mate_rec==null) continue;
										mateCigar = mate_rec.getCigar();
										mate_align_start = mate_rec.getAlignmentStart();
										}
									if(!testCoverage(tid2coverage[rec.getMateReferenceIndex()], coverage, mate_align_start, mateCigar)) {
										continue;
										}
									}
								applyCoverage(tid2coverage[rec.getReferenceIndex()], rec.getAlignmentStart(), rec.getCigar());
								w.addAlignment(rec);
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
