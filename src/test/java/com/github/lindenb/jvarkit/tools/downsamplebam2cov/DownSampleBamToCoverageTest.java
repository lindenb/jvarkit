package com.github.lindenb.jvarkit.tools.downsamplebam2cov;

import java.io.IOException;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.stream.IntStream;

import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import com.github.lindenb.jvarkit.tools.misc.SortSamRefName;
import com.github.lindenb.jvarkit.tools.tests.TestSupport;

import htsjdk.variant.utils.SAMSequenceDictionaryExtractor;

public class DownSampleBamToCoverageTest {
	

	
	@DataProvider(name = "src1")
	public Object[][] createData1() {
		final TestSupport support = new TestSupport();
		return (Object[][])IntStream.range(1, 6).
				mapToObj(V->support.resource("S"+V+".bam")).
				map(F->new Object[]{F}).
				toArray(N->new Object[N])
				;
		}
	
	@Test(dataProvider="src1")
	public void test1(final String samFile) throws IOException {
		final TestSupport support = new TestSupport();
		try {
		// limit to small ref
		if(SAMSequenceDictionaryExtractor.extractDictionary(Paths.get(samFile)).
				getReferenceLength() > 1_000_000) return;
		
		final Path out1 = support.createTmpPath(".bam");
		Assert.assertEquals(
				new  SortSamRefName().instanceMain(new String[] {
				"-o",out1.toString(),
				samFile
				}),0);
		
		
		support.assertIsValidBam(out1);
		
		final Path out2 = support.createTmpPath(".bam");
		final Path fq1 = support.createTmpPath(".fastq.gz");
		final Path fq2 = support.createTmpPath(".fastq.gz");
		final Path bed = support.createTmpPath(".bed");
		Assert.assertEquals(
			new  DownSampleBamToCoverage().instanceMain(new String[] {
				"-o",out2.toString(),
				"-R1",fq1.toString(),
				"-R2",fq2.toString(),
				"--write-depths",bed.toString(),
				"-n","2",
				"--contig-regex","RF.*",
				out1.toString()
			}),0);
		
		support.assertIsValidBam(out2);
		support.assertIsFastq(fq1);
		support.assertIsFastq(fq2);
		support.assertIsBed(bed);
		}
	finally
		{
		support.removeTmpFiles();
		}
	}
}
