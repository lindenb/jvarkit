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

import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Objects;
import java.util.OptionalInt;
import java.util.Set;
import java.util.stream.Collectors;

import com.github.lindenb.jvarkit.bio.AcidNucleics;
import com.github.lindenb.jvarkit.io.IOUtils;
import com.github.lindenb.jvarkit.lang.StringUtils;
import com.github.lindenb.jvarkit.locatable.SimpleInterval;
import com.github.lindenb.jvarkit.samtools.util.LocatableUtils;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMTag;
import htsjdk.samtools.SAMUtils;
import htsjdk.samtools.SamInputResource;
import htsjdk.samtools.fastq.FastqRecord;
import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.Locatable;
import htsjdk.samtools.util.ProgressLoggerInterface;
import htsjdk.samtools.util.SequenceUtil;
import htsjdk.samtools.util.StringUtil;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.VariantContext;

/** utilities for samtools */
public class BAMUtils {
	/** Explicit index file name delimiter see htslib manual */
	public static final String  HTS_IDX_DELIM="##idx##";
	/** return mate interval using BAMUtils.getMateEnd*/

public static Locatable getMateInterval(final SAMRecord rec) {
	if(!rec.getReadPairedFlag()) throw new IllegalStateException("read is not paired");
	if(rec.getMateUnmappedFlag()) throw new IllegalStateException("mate is not mapped");
	return  new SimpleInterval(
			rec.getMateReferenceName(),
			rec.getMateAlignmentStart(),
			BAMUtils.getMateEnd(rec)
			);
	}
	
/** get first sample name found in header or return default name */
public static String getSampleName(final SAMFileHeader hdr,final String defaultName) {
	return hdr.getReadGroups()
			.stream()
			.map(S->S.getSample())
			.filter(S->!StringUtils.isBlank(S))
			.findAny()
			.orElse(defaultName);
	}
/** get first sample name found in header or return simple name form bamFile */
public static String getSampleName(final SAMFileHeader hdr,final Path bamFile) {
	return getSampleName(hdr,IOUtils.getFilenameWithoutCommonSuffixes(bamFile));
	}
/** return all sample name in a bam file */
public static Set<String> getSampleNames(final SAMFileHeader hdr) {
	return hdr.getReadGroups().stream().map(R->R.getSample())
			.filter(R->!StringUtil.isBlank(R))
			.collect(Collectors.toSet());
	}

/** get mate end position or mate-start, */
public static int getMateEnd(final SAMRecord rec0) {
	if(!rec0.getReadPairedFlag() || rec0.getMateUnmappedFlag()) {
		throw new IllegalStateException("asking mate end but not paired or mate unaligned");
		}
    return rec0.hasAttribute(SAMTag.MC)?
    		SAMUtils.getMateAlignmentEnd(rec0):
    		rec0.getMateAlignmentStart();
    }

/** get mate mapping quality using SAMTag.MQ  */
public static OptionalInt getMateQuality(final SAMRecord rec0) {
	if(!rec0.getReadPairedFlag() || rec0.getMateUnmappedFlag()) {
		throw new IllegalStateException("asking map quality but not paired or mate unaligned");
		}
	if(!rec0.hasAttribute(SAMTag.MQ)) return OptionalInt.empty();
	final Object o = rec0.getAttribute(SAMTag.MQ);
	if(o==null || !(o instanceof Number)) return OptionalInt.empty();
	return OptionalInt.of(Number.class.cast(o).intValue());
	}

/**
 * Strip mapping information the mate SAMRecord.
 */
public static SAMRecord makeMateUnmapped(final SAMRecord rec) {
    rec.setMateUnmappedFlag(true);
    rec.setInferredInsertSize(0);
    rec.setProperPairFlag(false);
    rec.setMateReferenceIndex(SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX);
    rec.setMateAlignmentStart(SAMRecord.NO_ALIGNMENT_START);
    rec.setAttribute(SAMTag.MC, null);
    rec.setAttribute(SAMTag.MQ, null);
    return rec;
	}

/** split uri using '##idx##' as a delimiter. returned array has length=2. First item is the bam and is never null
 * second item is the bai or a null string
 * @param uri
 * @return
 */
public static String[] splitSamtoolsIdxDelim(final String uri) {
	if(StringUtils.isBlank(uri)) throw new IllegalArgumentException("splitSamtoolsIdxDelim: empty string");
	final int idx = uri.indexOf(HTS_IDX_DELIM);
	if(idx==0) {
		throw new IllegalArgumentException("string starts with "+HTS_IDX_DELIM+" "+uri);
		}
	else if(idx==-1) {
		return new String[] {uri,null};
		}
	else
		{
		final String l= uri.substring(0,idx);
		final String r = uri.substring(idx+HTS_IDX_DELIM.length());
		return new String[] {l,r.isEmpty()?null:r};
		}
	}

/**
 * Open SamInputResource from string, handle htslib's ##idx##
 * special string "-" open standard input
 */
public static SamInputResource newSamInputResource(final String uri) {
	if(StringUtils.isBlank(uri)) throw new IllegalArgumentException("newSamInputResource: empty string");
	if(uri.equals("-")) return SamInputResource.of(System.in);
	final String[] tokens = splitSamtoolsIdxDelim(uri);
	final SamInputResource si = SamInputResource.of(tokens[0]);
	if(!StringUtils.isBlank(tokens[1])) {
		if(IOUtil.isUrl(tokens[1])) {
			si.index(IOUtils.toURL(tokens[1]));
			}
		else
			{
			si.index(Paths.get(tokens[1]));
			}
		}
	return si;
	}

/** return true if these are a read and his mate */
public static boolean isReadAndHisMate(final SAMRecord rec, final SAMRecord mate)  {
    if (!rec.getReadPairedFlag()) return false;
    if (!mate.getReadPairedFlag()) return false;
    if (!rec.getReadName().equals(mate.getReadName())) return false;
    if( rec.getFirstOfPairFlag()  && mate.getSecondOfPairFlag()) return true;
    if( mate.getFirstOfPairFlag() && rec.getSecondOfPairFlag()) return true;
    return false;
    }

/** a SAMFileWriter that doesn't write anything */
private static class NilSAMFileWriter implements SAMFileWriter {
	private final SAMFileHeader hdr;
	private ProgressLoggerInterface progress;
	NilSAMFileWriter(final SAMFileHeader hdr) {
		this.hdr = hdr;
		}
	@Override
	public void setProgressLogger(ProgressLoggerInterface progress) {
		this.progress=progress;
		}
	@Override
	public SAMFileHeader getFileHeader() {
		return hdr;
		}
	@Override
	public void addAlignment(SAMRecord alignment) {
		if(progress!=null ) progress.record(alignment);
		}
	@Override
	public void close() {
		
		}
	}

/** return and SAMFileWriter that does nothing */
public static SAMFileWriter makeNilSAMFileWriter(final SAMFileHeader h) {
	return new NilSAMFileWriter(h);
	}

/** convert SAMRecord to fastq, reverse sequence if needed */
public static FastqRecord samToFastq(final SAMRecord rec) {
	String readString = SAMRecord.NULL_SEQUENCE==rec.getReadBases()?"":rec.getReadString();
	String baseQualities = SAMRecord.NULL_QUALS==rec.getBaseQualities()?
			StringUtils.repeat(readString.length(), '#'):
			rec.getBaseQualityString();

	
	if(!rec.getReadUnmappedFlag() && rec.getReadNegativeStrandFlag()) {
		readString = SequenceUtil.reverseComplement(readString);
		baseQualities = StringUtil.reverseString(baseQualities);
		}
	return new FastqRecord(
			rec.getReadName(),
			readString,
			"",
			baseQualities
			);
	}
/** if read overlap it's mate */
public static int getNonOverlapingEndExclusive(final SAMRecord rec) {
	if(rec.getReadUnmappedFlag()) {
		throw new IllegalStateException("read is unmapped");
		}
	final int end = rec.getAlignmentEnd();
	if(!rec.getReadPairedFlag()) return end + 1; //exclusive
	if(rec.getMateUnmappedFlag()) return end + 1 ; // exclusive
	if(!rec.getReferenceIndex().equals(rec.getMateReferenceIndex())) return end + 1 ; //exclusive
	final int mate_start = rec.getMateAlignmentStart();
	if( mate_start < rec.getAlignmentStart()) return end + 1 ;//mate is before, ignore, this is the mate that will be clipped not the current read
	if( mate_start > end) return end+1;// mate is after
	// same start end
	//TODO mate_start== rec.getAlignmentStart()
	return mate_start;
	}

/** create a new SAMRecord with only name/seq/qual , set flags:paired/1/2/failqual/dup/suppl/second */
public static SAMRecord createUnmappedRead(final SAMRecord rec) {
	final SAMRecord cp = new SAMRecord(Objects.requireNonNull(rec.getHeader(),"header must be associated"));
	
	cp.setReadName(rec.getReadName());
	
	if(rec.getReadPairedFlag()) {
		cp.setReadPairedFlag(true);
		cp.setFirstOfPairFlag(rec.getFirstOfPairFlag());
		cp.setSecondOfPairFlag(rec.getSecondOfPairFlag());
		}
	
	if(!rec.getReadUnmappedFlag() && rec.getReadNegativeStrandFlag()) {
		if(rec.getReadBases()==SAMRecord.NULL_SEQUENCE)
			{
			cp.setReadBases(SAMRecord.NULL_SEQUENCE);
			}
		else
			{
			cp.setReadString(SequenceUtil.reverseComplement(rec.getReadString()));
			}
		if(rec.getBaseQualities()==SAMRecord.NULL_QUALS)
			{
			cp.setBaseQualities(SAMRecord.NULL_QUALS);
			}
		else
			{
			cp.setBaseQualityString( StringUtil.reverseString(rec.getBaseQualityString()));
			}
		}
	else
		{
		cp.setReadBases(rec.getReadBases());
		cp.setBaseQualities(rec.getBaseQualities());
		}
	SAMUtils.makeReadUnmapped(cp);
	cp.setSecondaryAlignment(rec.isSecondaryAlignment());
    cp.setSupplementaryAlignmentFlag(rec.getSupplementaryAlignmentFlag());
    cp.setReadFailsVendorQualityCheckFlag(rec.getReadFailsVendorQualityCheckFlag());
	return cp;
	}	

/** basic toString for SAMRecord */
public static String toString(final SAMRecord rec) {
	final StringBuilder sb=new StringBuilder(rec.getReadName());
	if(!rec.getReadUnmappedFlag()) {
		sb.append(" ").append(LocatableUtils.toNiceString(rec)).append(rec.getReadNegativeStrandFlag()?"(-)":"(+)");
		if(rec.getReadPairedFlag()) {
			if(rec.getFirstOfPairFlag()) sb.append(":1/2");
			if(rec.getSecondOfPairFlag()) sb.append(":2/2");
			
		}
		
		
		sb.append(":").append(rec.getFlags());
		sb.append(":").append(rec.getCigarString());
		
		if(rec.getReadPairedFlag()) {
			if(rec.getMateUnmappedFlag()) {
				sb.append("-> unmapped");
				}
			else
				{
				sb.append("-> ").append(LocatableUtils.toNiceString(getMateInterval(rec))).append(rec.getMateNegativeStrandFlag()?"(-)":"(+)");;
				}
			}
		}
	return sb.toString();
	}
public static boolean samRecordsContainsVariant(final SAMRecord rec, final VariantContext ctx) {
	if(rec.getReadUnmappedFlag()) return false;
	if(!rec.overlaps(ctx)) return false;
	if(!AcidNucleics.isATGC(ctx.getReference())) return false;
	for(Allele alt:ctx.getAlternateAlleles()) {
		if(!AcidNucleics.isATGC(alt)) continue;
		}
	return false;
	}
}
