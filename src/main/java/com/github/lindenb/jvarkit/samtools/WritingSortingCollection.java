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
package com.github.lindenb.jvarkit.samtools;

import java.io.File;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import com.beust.jcommander.Parameter;
import com.github.lindenb.jvarkit.io.IOUtils;

/**
 * Parameter delegate for htsjdk writing sorting collection
 */
public class WritingSortingCollection
	{
	@Parameter(names={"--maxRecordsInRam"},description="When writing  files that need to be sorted, this will specify the number of records stored in RAM before spilling to disk. Increasing this number reduces the number of file  handles needed to sort a file, and increases the amount of RAM needed")
	public int maxRecordsInRam=50_000;
	
	@Parameter(names={"--tmpDir"},description= "tmp working directory. Default: java.io.tmpDir")
	private List<File> tmpDirs=new ArrayList<>();
	
	
	public WritingSortingCollection maxRecordsInRam(final int n)
		{
		this.maxRecordsInRam = n;
		return this;
		}
	public int getMaxRecordsInRam() { return this.maxRecordsInRam;}
	public List<File> getTmpDirectories() {
		final List<File> L= new ArrayList<>(this.tmpDirs);
		if(L.isEmpty() )
			{
			L.add(IOUtils.getDefaultTmpDir());
			}
		return L;
		}
	/** convert getTmpDirectories to Array of Path */
	public Path[] getTmpPaths() {
		return getTmpDirectories().stream().
				map(F->F.toPath()).
				toArray((i)->new Path[i]);
		}
	/** get One path */
	public Path getTmpPath() {
		return getTmpPaths()[0];
		}
	}	
