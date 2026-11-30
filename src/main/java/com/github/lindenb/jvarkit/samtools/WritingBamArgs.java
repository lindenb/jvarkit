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
import java.io.OutputStream;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.zip.Deflater;

import com.beust.jcommander.Parameter;
import com.github.lindenb.jvarkit.io.IOUtils;
import com.github.lindenb.jvarkit.log.Logger;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.util.AbstractProgressLogger;
import htsjdk.samtools.util.FileExtensions;
import htsjdk.samtools.util.ProgressLoggerInterface;

/** jcommander sub parameter for writing sam/bam files */
public class WritingBamArgs
	{
	private Path referenceFile = null;
	private ProgressLoggerInterface progressLogger = null;
	
	@Parameter(names={"--bamcompression"},description="Compression Level. 0: no compression. 9: max compression;")
	public int compressionLevel=5;
	@Parameter(names={"--samoutputformat"},description="Sam output format")
	public WritingSamReaderType samoutputformat = WritingSamReaderType.SAM;
	// no parameter please
	public boolean write_md5 = false;
	
	/** creates a SAMFileWriterFactory */
	public htsjdk.samtools.SAMFileWriterFactory createSAMFileWriterFactory() {
		final SAMFileWriterFactory sfw =  new SAMFileWriterFactory();
		int n= this.compressionLevel;
		if(n<0) n= Deflater.NO_COMPRESSION;
		if(n>9) n= Deflater.BEST_COMPRESSION;
		sfw.setCompressionLevel(n);
		return sfw;
		}
	
	public WritingBamArgs setProgressLogger(final Logger log) {
		if(log!=null) {
			return setProgressLogger(new AbstractProgressLogger("Records","Writer",1_000_000)
				{
				@Override
				protected void log(String... message) {
					log.info(String.join(" ", message));
					}
					});
				}
		return this;
		}
	
	public WritingBamArgs setWritingMD5(boolean write_md5) {
		this.write_md5 = write_md5;
		return this;
		}
	public boolean isWritingMD5() {
		return write_md5;
		}
	
	public WritingBamArgs setProgressLogger(final ProgressLoggerInterface progressLogger) {
		this.progressLogger = progressLogger;
		return this;
	}
	
	public WritingBamArgs setSamOutputFormat(WritingSamReaderType samoutputformat) {
		this.samoutputformat = samoutputformat;
		return this;
		}
	
	@Deprecated
	public WritingBamArgs setReferenceFile(final File referenceFile) {
		this.referenceFile = (referenceFile==null?null:referenceFile.toPath());
		return this;
		}
	
	public WritingBamArgs setReferencePath(final Path referenceFile) {
		this.referenceFile = referenceFile;
		return this;
		}
	
	public WritingBamArgs setCompressionLevel(final int compressionLevel) {
		this.compressionLevel = compressionLevel;
		return this;
		}
	public WritingBamArgs setBestCompression() {
		return setCompressionLevel(Deflater.BEST_COMPRESSION);
		}
	/** return reference file as java.io.File. default implementation returns null */
	@Deprecated
	public File getReferenceFile() {
		final Path p=getReferencePath();
		return p==null?null:p.toFile();
		}
	/** return reference file as java.nio.Path. default implementation returns null */
	public Path getReferencePath() {
		return this.referenceFile;
		}
	
	/** get File extension for creating output file , including the dot */
	public String getFileExtension() {
		return this.samoutputformat==null ?
				FileExtensions.SAM:
		        this.samoutputformat.getFileSuffix()
		        ;
		}
	
	public SAMFileWriter openSamWriter(final Path outputFileOrNull,final SAMFileHeader header,boolean presorted) {
		final htsjdk.samtools.SAMFileWriterFactory sfw= this.createSAMFileWriterFactory();
		final SAMFileWriter w;
		if(outputFileOrNull==null)
			{
			if( this.samoutputformat!=null &&
				this.samoutputformat.equals(WritingSamReaderType.BAM))
				{
				w = sfw.makeBAMWriter(header, presorted,stdout());
				}
			else if(this.samoutputformat!=null &&
					this.samoutputformat.equals(WritingSamReaderType.CRAM))
				{
				w = sfw.makeCRAMWriter(header,stdout(),getReferencePath());
				}
			else if(this.samoutputformat==null || this.samoutputformat.equals(WritingSamReaderType.SAM))
				{
				w = sfw.makeSAMWriter(header, presorted,stdout());
				}
			else
				{
				throw new IllegalStateException("Bad output format "+this.samoutputformat+" expected one of "+Arrays.toString(WritingSamReaderType.values()));
				}
			}
		else if(IOUtils.isDevNull(outputFileOrNull)) {
			w = BAMUtils.makeNilSAMFileWriter(header);
			}
		else
			{
			sfw.setCreateMd5File(isWritingMD5());
			w =  sfw.makeWriter(header, presorted, outputFileOrNull, getReferencePath());
			}
		if(this.progressLogger!=null) {
			w.setProgressLogger(this.progressLogger);
			}
		return w;
		}
	
	protected OutputStream stdout() {
		return System.out;
		}
	
	public SAMFileWriter openSAMFileWriter(final File outputFileOrNull,final SAMFileHeader header,boolean presorted) {
		return this.openSamWriter(outputFileOrNull==null?null:outputFileOrNull.toPath(),header,presorted);
		}
	}

