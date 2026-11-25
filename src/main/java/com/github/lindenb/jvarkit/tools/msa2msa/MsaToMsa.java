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
package com.github.lindenb.jvarkit.tools.msa2msa;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.List;

import com.beust.jcommander.Parameter;
import com.github.lindenb.jvarkit.jcommander.Launcher;
import com.github.lindenb.jvarkit.jcommander.Program;
import com.github.lindenb.jvarkit.log.Logger;
import com.github.lindenb.jvarkit.util.bio.fasta.FastaSequence;
import com.github.lindenb.jvarkit.util.bio.fasta.FastaSequenceReader;

import htsjdk.samtools.util.CloseableIterator;
import htsjdk.samtools.util.IOUtil;

/**
BEGIN_DOC

## Example

```bash
cat jeter.Fa
>X1
AAAAAAATAAAAGAAAAAA
>X2
ATAAAAATAAAAAAAAAAC
>X3
AAACAAATAAAAAAAAAAC
>X4
AAACAAATAAAAAAAAAAC

$ java -jar dist/jvarkit.jar msa2msa jeter.fa  -d 2 -R X1
>X1
AGA
>X2
AAC
>X3
CAC
>X4
CAC
```

END_DOC
*/
@Program(name="msa2msa",
description="takes a multiple fasta sequence alignement and output fastas with only positions with variation(s).",
keywords= {"newick","alignment","fasta"},
modificationDate="20261125",
creationDate = "20261125",
jvarkit_amalgamion = true
)
public class MsaToMsa extends Launcher {
	private static final Logger LOG = Logger.of(MsaToMsa.class);

	@Parameter(names={"-o","--output"},description=OPT_OUPUT_FILE_OR_STDOUT)
	private Path outputFile = null;
	@Parameter(names={"-d","--min-diff"},description="only output positions where there is at least 'x' differences. The first ")
	private int min_diff=1;
	@Parameter(names={"--write-positions"},description="write retained 1-based indexes in that file")
	private Path posFile = null;
	@Parameter(names={"-R","--ref","--reference"},description="name of the sequence that should be considered the reference sequence. Otherwise, use the first sequence")
	private String find_reference_name = null;
	@Parameter(names={"--skip-no-variant"},description="skip sequences without mutation (aside the main ref sequence)")
	private boolean skip_sequence_without_variant_flag=false;

	private static boolean is_different(char c1, char c2) {
		if(c1=='-') return false;
		if(c2=='-') return false;
		return Character.toUpperCase(c1)!=Character.toUpperCase(c2);
		}
	
	@Override
	public int doWork(final List<String> args) {
		if(min_diff<0) {
			LOG.error("bad value for --min-diff");
			return -1;
			}
		try {
			final String input = oneAndOnlyOneFile(args);
			final Path fasta = Paths.get(input);
			IOUtil.assertFileIsReadable(fasta);
			if(outputFile!=null && Files.exists(outputFile) && Files.isSameFile(fasta, outputFile)) {
				LOG.error("input==output");
				return -1;
				}
			final FastaSequenceReader fsq=new FastaSequenceReader();
			char[] main_seq =null;
			int[] count_diff=null;
			String main_sequence_name= null;
			
			/* search main sequence or first */
			try(CloseableIterator<FastaSequence> iter = fsq.iterator(fasta) ) {
				while(iter.hasNext()) {
					final FastaSequence seq=iter.next();
					if(this.find_reference_name==null || seq.getName().equals(this.find_reference_name)) {
						main_seq=new char[seq.length()];
						count_diff=new int[main_seq.length];
						main_sequence_name = seq.getName();
						for(int i=0;i< seq.length();i++) {
							main_seq[i]= seq.charAt(i);
							}
						Arrays.fill(count_diff, 0);
						break;
						}
					}
				}
			if(main_seq==null) {
				LOG.error("no sequence was found in "+fasta);
				return -1;
				}

			/* scan differences */
			try(CloseableIterator<FastaSequence> iter = fsq.iterator(fasta) ) {
				while(iter.hasNext()) {
					final FastaSequence seq=iter.next();
					if(seq.getName().equals(main_sequence_name)) continue;
					if(seq.length()!=main_seq.length) {
						LOG.error("expected sequence length for seq "+seq.getName()+"="+main_seq.length+" but got "+seq.length());
						return -1;
						}
					for(int i=0;i< seq.length();i++) {
						if( is_different( main_seq[i], seq.charAt(i)) ) {
							count_diff[i]++;
							}
						}
					}
				}
			if(Arrays.stream(count_diff).noneMatch(N->  N>=min_diff)) {
				LOG.warn("No position was present with at least "+min_diff+" variations. Exit with success anyway.");
				return 0;
				}
			if(posFile!=null) {
				try(PrintWriter pw = super.openPathOrStdoutAsPrintWriter(this.posFile)) {
					for(int i=0;i< count_diff.length;i++) {
						if(count_diff[i]< this.min_diff) continue;
						pw.println(String.valueOf(i+1));
						}
					}
				}
			
			try(CloseableIterator<FastaSequence> iter = fsq.iterator(fasta) ) {
				try(PrintWriter pw = super.openPathOrStdoutAsPrintWriter(this.outputFile)) {
					while(iter.hasNext()) {
						final FastaSequence seq = iter.next();
						
						if(skip_sequence_without_variant_flag && !seq.getName().equals(main_sequence_name)) {
							boolean got_diff=false;
							for(int i=0;i< seq.length();i++) {
								if( is_different( main_seq[i], seq.charAt(i)) ) {
									got_diff=true;
									break;
									}
								}
							if(!got_diff) continue;
							}
						int n=0;
						pw.print(">");
						pw.print(seq.getName());
						for(int i=0;i< count_diff.length;i++) {
							if(count_diff[i]< this.min_diff) continue;
							if(n%60==0) pw.print("\n");;
							pw.print(seq.charAt(i));
							n++;
							}
						pw.println();
						}
					pw.flush();
					}
				}
			return 0;
			}
		catch(Throwable err) {
			LOG.error(err);
			return -1;
			}
		}
	public static void main(String[] args) {
		new MsaToMsa().instanceMainWithExit(args);
		}

}
