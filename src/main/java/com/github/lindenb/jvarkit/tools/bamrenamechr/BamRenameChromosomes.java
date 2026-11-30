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
package com.github.lindenb.jvarkit.tools.bamrenamechr;

import java.nio.file.Path;
import java.util.List;
import java.util.Objects;

import com.beust.jcommander.Parameter;
import com.beust.jcommander.ParametersDelegate;
import com.github.lindenb.jvarkit.bio.SequenceDictionaryUtils;
import com.github.lindenb.jvarkit.jcommander.Launcher;
import com.github.lindenb.jvarkit.jcommander.Program;
import com.github.lindenb.jvarkit.lang.StringUtils;
import com.github.lindenb.jvarkit.log.Logger;
import com.github.lindenb.jvarkit.samtools.SAMRecordContigRenamer;
import com.github.lindenb.jvarkit.util.bio.fasta.ContigNameConverter;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileHeader.SortOrder;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMRecordIterator;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SamInputResource;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.variant.utils.SAMSequenceDictionaryExtractor;

/**
BEGIN_DOC


## Example

```bash

java -jar dist/jvarkit.jar bamrenamechr --dict out.dict
   samtools-0.1.19/examples/toy.sam

@HD	VN:1.4	SO:unsorted
@SQ	SN:CHROM1	LN:45
@SQ	SN:CHROM2	LN:40
@PG	ID:0	PN:com.github.lindenb.jvarkit.tools.misc.ConvertBamChromosomes	VN:dfab75cb8c06e47e9989e59df62ec8f3242934c4	CL:-f /dev/fd/63 /commun/data/packages/samtools-0.1.19/examples/toy.sam
r001	163	CHROM1	7	30	8M4I4M1D3M	=	37	39	TTAGATAAAGAGGATACTG	*	XX:B:S,12561,2,20,112
r002	0	CHROM1	9	30	1S2I6M1P1I1P1I4M2I	*	0	0	AAAAGATAAGGGATAAA	*
r003	0	CHROM1	9	30	5H6M	*	0	0	AGCTAA	*
r004	0	CHROM1	16	30	6M14N1I5M	*	0	0	ATAGCTCTCAGC	*
r003	16	CHROM1	29	30	6H5M	*	0	0	TAGGC	*
r001	83	CHROM1	37	30	9M	=	7	-39	CAGCGCCAT	*
x1	0	CHROM2	1	30	20M	*	0	0	AGGTTTTATAAAACAAATAA	????????????????????
x2	0	CHROM2	2	30	21M	*	0	0	GGTTTTATAAAACAAATAATT	?????????????????????
x3	0	CHROM2	6	30	9M4I13M	*	0	0	TTATAAAACAAATAATTAAGTCTACA	??????????????????????????
x4	0	CHROM2	10	30	25M	*	0	0	CAAATAATTAAGTCTACAGAGCAAC	?????????????????????????
x5	0	CHROM2	12	30	24M	*	0	0	AATAATTAAGTCTACAGAGCAACT	????????????????????????
x6	0	CHROM2	14	30	23M	*	0	0	TAATTAAGTCTACAGAGCAACTA	???????????????????????

```

## See also

  * https://github.com/lindenb/jvarkit/blob/master/src/main/resources/chromnames/g1kv37_to_hg19.tsv
  * https://github.com/lindenb/jvarkit/blob/master/src/main/resources/chromnames/hg19_to_g1kv37.tsv
  * [[VcfRenameChromosomes]]
  * http://plindenbaum.blogspot.fr/2013/07/g1kv37-vs-hg19.html



END_DOC

 */
@Program(
	name="bamrenamechr",
	description="Convert the names of the chromosomes in a BAM file",
	keywords={"sam","bam","chromosome","contig"},
	modificationDate="20191210",
	creationDate="20261117",
	biostars={13462,9479387},
	jvarkit_amalgamion =  true,
	menu="BAM Manipulation"
	)
public class BamRenameChromosomes
	extends Launcher
	{
	private static final Logger LOG = Logger.of(BamRenameChromosomes.class);
	
	
	@Parameter(names={"-i","--ignore"},description="If the tool cannot convert a contig, skip the read ")
	private boolean skip_on_not_found = false;
	@Parameter(names={"--dict"},description="Use this new dictionary "+DICTIONARY_SOURCE,required=true)
	private Path dictSource=null;
	@Parameter(names={"-R","--reference"},description="For Reading CRAM. "+INDEXED_FASTA_REFERENCE_DESCRIPTION)
	private Path faidx=null;
	@Parameter(names={"-o","--out"},description=OPT_OUPUT_FILE_OR_STDOUT)
	private Path output= null;
	@ParametersDelegate
	private com.github.lindenb.jvarkit.samtools.WritingBamArgs writingBamArgs = new com.github.lindenb.jvarkit.samtools.WritingBamArgs();

	
	
	@Override
	public int doWork(final List<String> args) {
		try
			{
			final SamReaderFactory srf = super.createSamReaderFactory();
			if(this.faidx!=null) srf.referenceSequence(this.faidx);
			
			final String input = oneFileOrNull(args);
			try(SamReader sr=(input==null?srf.open(SamInputResource.of(stdin())): srf.open(SamInputResource.of(input)))) {
				final SAMFileHeader inHeader = Objects.requireNonNull(sr.getFileHeader(),"File header missing");
				final SAMSequenceDictionary dictIn = SequenceDictionaryUtils.extractRequired(inHeader);
				final SAMFileHeader outHeader = inHeader.clone();
				
				//create new sequence dict
				final SAMSequenceDictionary dictOut  = SAMSequenceDictionaryExtractor.extractDictionary(this.dictSource);
				final ContigNameConverter ctgConvert = ContigNameConverter.fromOneDictionary(dictOut);
				outHeader.setSequenceDictionary(dictOut);
				
				// check order of dictionaries, do we need to set the sort order ?
				int prev_out_index=-1;
				boolean output_is_sorted = true;
				for(int i=0;i< dictIn.size();i++)
					{
					final String si = dictIn.getSequence(i).getSequenceName();
					final String so = ctgConvert.apply(si);
					if(StringUtils.isBlank(so)) continue;
					final int o_index = dictOut.getSequenceIndex(so);
					if(o_index < prev_out_index  ) {
						output_is_sorted = false;
						LOG.info("output will NOT be sorted");
						break;
						}
					prev_out_index= o_index;
					}
				
				if(!output_is_sorted || !this.skip_on_not_found)
					{
					outHeader.setSortOrder(SortOrder.unsorted);
					}
				else
					{
					outHeader.setSortOrder(SortOrder.coordinate);
					}
				final SAMRecordContigRenamer samRecordContigRenamer = new SAMRecordContigRenamer(outHeader);
				samRecordContigRenamer.setMode(this.skip_on_not_found?SAMRecordContigRenamer.Mode.return_null:SAMRecordContigRenamer.Mode.set_unmapped);
	
				long num_ignored=0L;
				try(SAMFileWriter sfw = this.writingBamArgs.openSamWriter(this.output, outHeader, true)) {
					
					
					
					try(SAMRecordIterator iter=sr.iterator()) {
						while(iter.hasNext()) {
							final SAMRecord rec0 = iter.next();
							final SAMRecord rec = samRecordContigRenamer.apply(rec0);
							if(rec==null) {
								num_ignored++;
								continue;
								}
							sfw.addAlignment(rec);
							} //while
						}//sr.iterator
					
					} //samwriter
				if(!samRecordContigRenamer.getUnmappedChromosomes().isEmpty())
					{
					LOG.warning("Unmapped chromosomes: "+samRecordContigRenamer.getUnmappedChromosomes());
					}
				LOG.warning("skipped record N="+num_ignored);
				}//end reader
			return 0;
			}
		catch(final Throwable err)
			{
			LOG.error(err);
			return -1;
			}
		}
	

	public static void main(final String[] args)
		{
		new BamRenameChromosomes().instanceMainWithExit(args);
		}
	}
