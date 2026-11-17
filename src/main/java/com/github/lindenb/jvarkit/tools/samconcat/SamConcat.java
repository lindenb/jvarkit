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


History:
* 2016 creation

*/
package com.github.lindenb.jvarkit.tools.samconcat;

import java.io.BufferedReader;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.function.Predicate;
import java.util.function.UnaryOperator;
import java.util.stream.Collectors;

import com.beust.jcommander.Parameter;
import com.beust.jcommander.ParametersDelegate;
import com.github.lindenb.jvarkit.bed.BedLineReader;
import com.github.lindenb.jvarkit.bio.SequenceDictionaryUtils;
import com.github.lindenb.jvarkit.io.IOUtils;
import com.github.lindenb.jvarkit.jcommander.Launcher;
import com.github.lindenb.jvarkit.jcommander.Program;
import com.github.lindenb.jvarkit.lang.StringUtils;
import com.github.lindenb.jvarkit.log.Logger;
import com.github.lindenb.jvarkit.samtools.BAMUtils;
import com.github.lindenb.jvarkit.samtools.SAMRecordContigRenamer;
import com.github.lindenb.jvarkit.util.JVarkitVersion;
import com.github.lindenb.jvarkit.util.bio.fasta.ContigNameConverter;

import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMProgramRecord;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMTag;
import htsjdk.samtools.SamFiles;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.reference.ReferenceSequenceFile;
import htsjdk.samtools.reference.ReferenceSequenceFileFactory;
import htsjdk.samtools.util.CloseableIterator;
import htsjdk.samtools.util.FileExtensions;
import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.IntervalTreeMap;
import htsjdk.samtools.util.Locatable;
import htsjdk.samtools.util.SequenceUtil;


/**

BEGIN_DOC

## Examples

```
$ find /path/to -type f -name "*.bam" > bams.list && java -jar dist/jvarkit.jar samconcat bams.list
$ java -jar dist/jvarkit.jar samconcat dir/*.bam
$ java -jar dist/jvarkit.jar samconcat --bed in.bed dir/*.bam
```


END_DOC

 */
@Program(name="samconcat",
	description="concat sam files",
	keywords={"sam","bam"},
	creationDate = "20160922",
	modificationDate = "20261117",
	menu="BAM Manipulation"
	 )
public class SamConcat extends Launcher
	{
	private static final Logger LOG = Logger.of(SamConcat.class);


	@Parameter(names={"-o","--output"},description=OPT_OUPUT_FILE_OR_STDOUT)
	private Path outputFile = null;
	@Parameter(names={"-B","--bed"},description="Limit analysis to this BED")
	private Path bedPath = null;
	@Parameter(names={"-R","--reference"},description=INDEXED_FASTA_REFERENCE_DESCRIPTION)
	private Path references = null;
	@Parameter(names={"-Q","--mapq"},description="min mapq")
	private int mapq = 0;
	@Parameter(names={"--unmapped"},description="skip unmapped")
	private boolean skip_unmapped=false;
	@Parameter(names={"--secondary"},description="skip secondary")
	private boolean skip_secondary=false;
	@Parameter(names={"--supplementary"},description="skip supplementary")
	private boolean skip_supplementary=false;
	@Parameter(names={"--duplicate"},description="skip duplicate")
	private boolean skip_duplicate=false;

	
	@ParametersDelegate
	private WritingBamArgs writingBamArgs = new WritingBamArgs();
	
	
	private static class BamInfo {
		final Path bam;
		Path fasta= null;
		BamInfo(Path bam) {
			this.bam = bam;
			}
		}
	
	

	
	private static CloseableIterator<SAMRecord> openIterator(SamReader sr,final SAMSequenceDictionary dictIn,final ContigNameConverter ctgConvert,final List<Locatable> intervals) {
		CloseableIterator<SAMRecord>  iter;
		if(intervals==null) {
			iter= sr.iterator();
			}
		else
			{
			iter = sr.queryOverlapping(QueryInterval.optimizeIntervals(
					intervals.stream()
						.filter(R->dictIn.getSequence(R.getContig())!=null && !StringUtils.isBlank(ctgConvert.apply(R.getContig())))
						.map(R->new QueryInterval(dictIn.getSequenceIndex(R.getContig()), R.getStart(), R.getEnd()))
						.toArray(N->new QueryInterval[N])
					));
			}
		return iter;
		}
	
	
	
	@Override
	public int doWork(final List<String> args) {
		try
			{
			List<Path> bamsPaths = IOUtils.unrollPaths(args);
			// read bam paths friom stdin
			if(bamsPaths.isEmpty()) {
				try(BufferedReader r= IOUtils.openStdinForBufferedReader()) {
					bamsPaths = r.lines().filter(L->!(L.startsWith("#") || StringUtils.isBlank(L))).map(L->Paths.get(L)).toList();
					}
				}
			if(bamsPaths.isEmpty()) {
				LOG.error("input missing");
				return -1;
				}
			final Map<SAMSequenceDictionary,Path> dict2path = new HashMap<>();
			if(this.references!=null) {
				for(Path fai:  IOUtils.unrollPath(this.references)) {
					try(ReferenceSequenceFile rf = ReferenceSequenceFileFactory.getReferenceSequenceFile(fai)) {
						final SAMSequenceDictionary dict= SequenceDictionaryUtils.extractRequired(rf);
						dict2path.put(dict, fai);
						}
					}
				}
			
			SAMFileHeader headerOut = null;
			SAMSequenceDictionary dictOut = null;
			final SamReaderFactory srf= super.createSamReaderFactory();
			final List<BamInfo> bams = bamsPaths.stream().map(B->new BamInfo(B)).collect(Collectors.toList());
			final Map<String,SAMProgramRecord> programid2prog = new HashMap<>();
			for(BamInfo bi:bams) {
				final SAMFileHeader hdr= srf.getFileHeader(bi.bam);
				final SAMSequenceDictionary dict= SequenceDictionaryUtils.extractRequired(hdr);
				
				if(headerOut==null) {
					dictOut = dict;
					headerOut = new SAMFileHeader(dictOut);
					headerOut.setSortOrder(SAMFileHeader.SortOrder.unsorted);//always unsorted because we might fetch the mate out of the BED
					//headerOut.setGroupOrder(SAMFileHeader.GroupOrder.none);
					JVarkitVersion.getInstance().addMetaData(this, headerOut);
					}
				
				if(SequenceUtil.areSequenceDictionariesEqual(dict, dictOut)) {
					LOG.warn("bam file "+bi.bam+" has not the same dictionary that the output file. Some reads with incompatible chromosomes may be misssing.");
					}
				
				bi.fasta =  dict2path.get(dict);
				if(bi.fasta==null && bi.bam.getFileName().toString().endsWith(FileExtensions.CRAM)) {
					LOG.error("cannot find fasta for cram file "+bi.bam);
					return -1;
					}
				if(this.bedPath!=null && SamFiles.findIndex(bi.bam)==null) {
					LOG.error("cannot find index for "+bi.bam);
					return -1;
					}
				for(SAMReadGroupRecord rg: hdr.getReadGroups()) {
					headerOut.addReadGroup(rg);
					}
				for(SAMProgramRecord pg:hdr.getProgramRecords()) {
					programid2prog.put(pg.getProgramGroupId(), pg);
					}
				}
			for(SAMProgramRecord pg: programid2prog.values()) {
				headerOut.addProgramRecord(pg);
				}
			final SAMProgramRecord pg=headerOut.createProgramRecord();
			pg.setCommandLine(super.getProgramCommandLine().replace('\t', ' '));
			pg.setProgramName(getProgramName());
			pg.setProgramVersion(getVersion());
				
			
			final List<Locatable> intervals;
			final IntervalTreeMap<Boolean> intervalTreeMap;
			if(this.bedPath!=null) {
				try(BedLineReader blr = BedLineReader.openPath(this.bedPath)) {
					blr.setContigNameConverter(dictOut);
					intervalTreeMap =blr.toIntervalTreeMap(B->Boolean.TRUE);
					intervals = intervalTreeMap.keySet().stream().collect(Collectors.toList());
					}
				}
			else
				{
				intervalTreeMap = null;
				intervals=null;
				}
			final Predicate<SAMRecord> acceptSAMRecord = R->{
				if(R.getMappingQuality()<mapq) return false;
				// contig converter set unmapped to supplementary or seconday
				if(R.getReadUnmappedFlag() && R.isSecondaryOrSupplementary()) {
					return false;
					}
				if(R.getDuplicateReadFlag() && this.skip_duplicate) return false; 
				if(R.getMateUnmappedFlag() && this.skip_unmapped) return false; 
				if(R.isSecondaryAlignment() && this.skip_secondary) return false; 
				if(R.getSupplementaryAlignmentFlag() && this.skip_supplementary) return false; 
				return true;
				};
				
			final UnaryOperator<SAMRecord> sanitize = R->{
				if(R==null) return null;
				R.setAttribute(SAMTag.PG, null);
				return R;
				};
				
			final SAMRecordContigRenamer contigRenamer= new SAMRecordContigRenamer(headerOut);
			contigRenamer.setMode(SAMRecordContigRenamer.Mode.set_unmapped);
			final ContigNameConverter ctgConvert = ContigNameConverter.fromOneDictionary(dictOut);
			
			try(SAMFileWriter out = this.writingBamArgs.openSamWriter(this.outputFile, headerOut, true)){
				for(BamInfo bi:bams) {
					SamReader mateSr=null;
					try(SamReader sr=srf.referenceSequence(bi.fasta).open(bi.bam)) {
						final SAMFileHeader hdr=sr.getFileHeader();
						final SAMSequenceDictionary dictIn= SequenceDictionaryUtils.extractRequired(hdr);
						final boolean same_dictionaries = SequenceUtil.areSequenceDictionariesEqual(dictIn, dictOut);
						if(this.bedPath!=null) {
							mateSr=srf.referenceSequence(bi.fasta).open(bi.bam);
							}
						
						try(CloseableIterator<SAMRecord> iter=openIterator(sr,dictIn, ctgConvert,intervals)) {
							while(iter.hasNext()) {
								final SAMRecord rec0= iter.next();
								
								
								final SAMRecord rec = (same_dictionaries? rec0 : contigRenamer.apply(mateSr==null?rec0:rec0.deepCopy()));/* we need  copy if we later need to find the mate */
										
								if(rec==null) continue;
								if(acceptSAMRecord.test(rec)) {
									
									out.addAlignment(sanitize.apply(rec));
									}
								
								if(mateSr!=null &&
										rec.getReadPairedFlag() && 
										!rec.getMateUnmappedFlag() &&
										!intervalTreeMap.containsOverlapping(new Interval(rec.getMateReferenceName(),rec.getMateAlignmentStart(),BAMUtils.getMateEnd(rec)))
										)
									{
									final SAMRecord mater0= mateSr.queryMate(rec0);
									if(mater0!=null) {
										final SAMRecord mater = (same_dictionaries? mater0:contigRenamer.apply(mater0));
										if(mater!=null && 
											acceptSAMRecord.test(mater) &&
											(mater.getReadUnmappedFlag() || !intervalTreeMap.containsOverlapping(mater)) /* check again, because we might not have the mate 'end' */)  {
											out.addAlignment(sanitize.apply(mater));
											}
										}
									}
								} /* end while iter */
							}
							finally {
								if(mateSr!=null) {
									mateSr.close();
								}
							}
						
						}
					}
			
				}
				
			return 0;
			}
		catch(final Throwable err) 
			{
			LOG.error(err);
			return -1;
			}
		}
	

	public static void main(final String[] args) {
		new SamConcat().instanceMainWithExit(args);
		}
	}
