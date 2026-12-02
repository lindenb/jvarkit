package com.github.lindenb.jvarkit.tools.samconcat;

import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.List;

import org.testng.Assert;
import org.testng.annotations.Test;

import com.github.lindenb.jvarkit.tools.tests.TestSupport;

public class SamConcatTest {

	@Test
	public void withBed() throws Exception {
		final  TestSupport support =new TestSupport();
		try {
			final Path bed = support.createTmpBed(Paths.get(support.resource("rotavirus_rf.dict")));
			final Path outSAM = support.createTmpPath(".sam");
			final List<String> args= new ArrayList<>();
			args.add("-o");
			args.add(outSAM.toString());
			args.add("--bed"); args.add(bed.toString());
			args.add("-R"); args.add(support.resource("rotavirus_rf.fa"));
			args.add(support.resource("S1.bam"));
			args.add(support.resource("S2.bam"));
			args.add(support.resource("S3.bam"));
			args.add(support.resource("S4.bam"));
			
			Assert.assertEquals(new SamConcat().instanceMain(args), 0);
			support.assertIsValidBam(outSAM);
		}
		finally {
			support.removeTmpFiles();
		}
	}
	
	@Test
	public void noBed() throws Exception {
		final  TestSupport support =new TestSupport();
		try {
			final Path outSAM = support.createTmpPath(".sam");
			final List<String> args= new ArrayList<>();
			args.add("-o");
			args.add(outSAM.toString());
			args.add("-R"); args.add(support.resource("rotavirus_rf.fa"));
			args.add(support.resource("S1.bam"));
			args.add(support.resource("S2.bam"));
			args.add(support.resource("S3.bam"));
			args.add(support.resource("S4.bam"));
			
			Assert.assertEquals(new SamConcat().instanceMain(args), 0);
			support.assertIsValidBam(outSAM);
		}
		finally {
			support.removeTmpFiles();
		}
	}

	
}
