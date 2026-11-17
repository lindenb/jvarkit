/*
 * The MIT License
 *
 * Copyright (c) 2009 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */
package com.github.lindenb.jvarkit.samtools;

import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Objects;
import java.util.Set;
import java.util.function.UnaryOperator;


import com.github.lindenb.jvarkit.bio.SequenceDictionaryUtils;
import com.github.lindenb.jvarkit.lang.CharSplitter;
import com.github.lindenb.jvarkit.lang.StringUtils;
import com.github.lindenb.jvarkit.util.bio.fasta.ContigNameConverter;

import htsjdk.samtools.SAMException;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMTag;
import htsjdk.samtools.SAMUtils;

/** rename contigs in a SAMRecord */
public class SAMRecordContigRenamer implements UnaryOperator<SAMRecord> {
public static enum Mode { return_null,set_unmapped,raise_exception;}
private final SAMFileHeader headerOut;
private final ContigNameConverter ctgConvert;
private long num_ignored = 0L;
private Mode mode = Mode.return_null;
private boolean ignore_SA_tag = false;
private final Set<String> unmappedChromosomes = new HashSet<>();
public SAMRecordContigRenamer(final SAMFileHeader headerOut) {
	this.headerOut = Objects.requireNonNull(headerOut);
	final SAMSequenceDictionary dictOut = SequenceDictionaryUtils.extractRequired(this.headerOut);
	ctgConvert = ContigNameConverter.fromOneDictionary(dictOut);
	}

private String convert(final String contig) {
	final String newCtg= ctgConvert.apply(contig);
	if(StringUtils.isBlank(newCtg)) {
		unmappedChromosomes.add(contig);
		}
	return newCtg;
	}

public void setMode(Mode mode) {
	this.mode = mode;
	}
public Set<String> getUnmappedChromosomes() {
	return unmappedChromosomes;
	}

private SAMRecord failure(SAMRecord rec,boolean read_unmapped,boolean mate_unmapped) {
	switch(this.mode) {
		case return_null: return null;
		case raise_exception: throw new SAMException("Cannot remap SAM record "+rec+" to new reference");
		case set_unmapped: {
			if(read_unmapped) {
				SAMUtils.makeReadUnmapped(rec);
				}
			if(mate_unmapped) {
				BAMUtils.makeMateUnmapped(rec);
				}
			return rec;
			}
		default: throw new IllegalArgumentException(this.mode.name());
		}
}

@Override
public SAMRecord apply(final SAMRecord rec) {
	String newName1=null;
	String newName2=null;
	boolean failure_read = false;
	boolean failure_mate = false;
	if(!SAMRecord.NO_ALIGNMENT_REFERENCE_NAME.equals(rec.getReferenceName()))
		{
		newName1= convert(rec.getReferenceName());
		}
	if(rec.getReadPairedFlag() && !SAMRecord.NO_ALIGNMENT_REFERENCE_NAME.equals(rec.getMateReferenceName()))
		{
		newName2= convert(rec.getMateReferenceName());
		}
	rec.setHeader(this.headerOut);

	if(!SAMRecord.NO_ALIGNMENT_REFERENCE_NAME.equals(rec.getReferenceName()))
		{
		if(StringUtils.isBlank(newName1)) {
			failure_read = true;
			}
		else
			{
			rec.setReferenceName(newName1);
			}
		}
	if(rec.getReadPairedFlag() && !SAMRecord.NO_ALIGNMENT_REFERENCE_NAME.equals(rec.getMateReferenceName()))
		{
		if(StringUtils.isBlank(newName2)) {
			failure_mate=true;
			}
		else
			{
			rec.setMateReferenceName(newName2);
			}
		}

	if(!ignore_SA_tag && rec.hasAttribute(SAMTag.SA.name()))
		{
		final Object sa = rec.getStringAttribute(SAMTag.SA.name());
		if(sa!=null && (sa instanceof String)) {
			final String tokens[]= CharSplitter.SEMICOLON.split(String.class.cast(sa));
			final List<String> L = new ArrayList<>(tokens.length);
			for(final String semiColonStr:tokens) {
				final String commaStrs[] = CharSplitter.COMMA.split(semiColonStr);
				final String newctg = convert(commaStrs[0]);
				if(newctg==null) continue;
				commaStrs[0]=newctg;
				L.add(String.join(",", commaStrs));
				}
			if(L.isEmpty())
				{
				rec.setAttribute(SAMTag.SA.name(),null);
				}
			else
				{
				rec.setAttribute(SAMTag.SA.name(),String.join(";",L));
				}
			}
		}
	
	if(failure_read || failure_mate) {
		return failure(rec, failure_read, failure_mate);
		}

	return rec;
	}

}
