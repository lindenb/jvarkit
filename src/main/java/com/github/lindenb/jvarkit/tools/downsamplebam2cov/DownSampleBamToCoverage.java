package com.github.lindenb.jvarkit.tools.downsamplebam2cov;

import java.io.File;
import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;

import com.beust.jcommander.Parameter;
import com.github.lindenb.jvarkit.bio.SequenceDictionaryUtils;
import com.github.lindenb.jvarkit.fastq.FastqPairedReaderFactory;
import com.github.lindenb.jvarkit.fastq.FastqPairedWriter;
import com.github.lindenb.jvarkit.fastq.FastqPairedWriterFactory;
import com.github.lindenb.jvarkit.jcommander.Launcher;
import com.github.lindenb.jvarkit.log.Logger;
import com.github.lindenb.jvarkit.samtools.BAMUtils;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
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

    @Parameter(names={"-R1","--forward"},description="Save fastq_R1 to file (default: stdout)")
    private File forwardFQFile = null;

    @Parameter(names={"-R2","--reverse"},description="Save fastq_R2 to file (default: interlaced with forward)")
    private File reverseFQFile = null;

	
    private FastqPairedWriter openFastqWriter()  throws IOException {
    	if(forwardFQFile==null) return FastqPairedWriterFactory.createNullWriter();
    	final FastqPairedWriterFactory wf = new FastqPairedWriterFactory();
    	if(forwardFQFile!=null && reverseFQFile==null) {
    		return wf.open(forwardFQFile);
    		}
    	else
    		{
    		return wf.open(forwardFQFile,reverseFQFile);
    		}
    	}

    
	@Override
	public int doWork(List<String> args) {
		if(expect_coverage_int<1 || expect_coverage_int>= Byte.MAX_VALUE) {
			LOG.error("coverage should be 1<= "+expect_coverage_int+" < "+ Byte.MAX_VALUE);
			return -1;
			}
		if(forwardFQFile==null && reverseFQFile!=null) {
			LOG.error("R2 defined but R1 is not");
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
				try(SamReader sr2 = srf.open(BAMUtils.newSamInputResource(input))) {
					try(CloseableIterator<SAMRecord> iter=sr1.iterator()) {
						try(FastqPairedWriter fq_paired_w= openFastqWriter()) {
							while(iter.hasNext()) {
								final SAMRecord rec = iter.next();
								if(rec.getReadUnmappedFlag()) continue;
								if(rec.isSecondaryOrSupplementary()) continue;
								if(!rec.getReadPairedFlag())continue;
								if(rec.getMateUnmappedFlag()) continue;
								if(tid2coverage[rec.getReferenceIndex()]==null) continue;
								}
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
