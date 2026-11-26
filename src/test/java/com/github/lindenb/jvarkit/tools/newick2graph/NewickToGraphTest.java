package com.github.lindenb.jvarkit.tools.newick2graph;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

import org.testng.Assert;
import org.testng.annotations.Test;

import com.github.lindenb.jvarkit.tools.tests.TestSupport;

public class NewickToGraphTest {

	@Test
	public void testXml() throws IOException {
		final TestSupport support=new TestSupport();
		try {
			Path newick = support.createTmpPath(".txt");
			Files.writeString(newick, "(A:0.1,B:0.2,(C:0.3,D:0.4):0.5);");
			Path out = support.createTmpPath(".xml");

			Assert.assertEquals(new NewickToGraph().instanceMain(new String[] {
					"-o",out.toString(),
					"--format","xml",
					newick.toString()
					}),0);
			support.assertIsXml(out);
			}
		finally {
			support.removeTmpFiles();
		}
	}
}