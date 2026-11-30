# DownSampleBamToCoverage

![Last commit](https://img.shields.io/github/last-commit/lindenb/jvarkit.png)

Downsample/CAP a bam to a given coverage


## Usage


This program is now part of the main `jvarkit` tool. See [jvarkit](JvarkitCentral.md) for compiling.


```
Usage: java -jar dist/jvarkit.jar downsamplebam2cov  [options] Files

Usage: downsamplebam2cov [options] Files
  Options:
    -R0, --R0
      save other reads to fastq file. Disabled by default. Use a filename or, 
      '-' or 'stdout'.
    -R1, --R1
      save reads R1 to fastq file. Disabled by default. Use a filename or, '-' 
      or 'stdout'
    -R2, --R2
      save reads R2 to fastq file. if undefined but if R1 is defined, reads 
      will be saved as interleaved. . Disabled by default.
    --bamcompression
      Compression Level. 0: no compression. 9: max compression;
      Default: 5
    --contig-regex
      Export only reads mapped on the chromosomes matching that regular 
      expression. 
      Default: (chr)?[0-9]+
    -n, -c, --coverage
      Max coverage
      Default: 1
    --disable-overlap-detection
      disable paired read overlap detection
      Default: false
    -h, --help
      print help and exit
    --helpFormat
      What kind of help. One of [usage,markdown,xml].
    --keep-duplicates
      keep reads with duplicate flags
      Default: false
    --keep-failing_quality
      keep reads failing vendor quality
      Default: false
    --keep-orphan
      keep reads where mate was lost
      Default: false
    --ubam, --ucram, --make-unmapped
      Make the reads unmapped.
      Default: false
    -Q, --mapq
      min mapping quality
      Default: 0
    -o, --out
      Output file. Optional . Default: stdout. The special path '/dev/null' 
      disable the sam writing
    --paired-only
      All reads must be in paired-end (discard single end), both reads must be 
      mapped (discard read if mate unmapped)
      Default: false
    -R, --ref
      For reading/writing CRAM files. Indexed fasta Reference file. This file 
      must be indexed with samtools faidx and with picard/gatk 
      CreateSequenceDictionary or samtools dict
    --remove-discordants
      remove paired reads mapping on different chromosomes
      Default: false
    --samoutputformat
      Sam output format
      Default: SAM
      Possible Values: [BAM, SAM, CRAM]
    --version
      print version and exit
    --write-depths
      write bed with mean and median depths to that file

```


## Keywords

 * sam
 * bam



## Creation Date

20261128

## Source code 

[https://github.com/lindenb/jvarkit/tree/master/src/main/java/com/github/lindenb/jvarkit/tools/downsamplebam2cov/DownSampleBamToCoverage.java](https://github.com/lindenb/jvarkit/tree/master/src/main/java/com/github/lindenb/jvarkit/tools/downsamplebam2cov/DownSampleBamToCoverage.java)

### Unit Tests

[https://github.com/lindenb/jvarkit/tree/master/src/test/java/com/github/lindenb/jvarkit/tools/downsamplebam2cov/DownSampleBamToCoverageTest.java](https://github.com/lindenb/jvarkit/tree/master/src/test/java/com/github/lindenb/jvarkit/tools/downsamplebam2cov/DownSampleBamToCoverageTest.java)


## Contribute

- Issue Tracker: [http://github.com/lindenb/jvarkit/issues](http://github.com/lindenb/jvarkit/issues)
- Source Code: [http://github.com/lindenb/jvarkit](http://github.com/lindenb/jvarkit)

## License

The project is licensed under the MIT license.

## Citing

Should you cite **downsamplebam2cov** ? [https://github.com/mr-c/shouldacite/blob/master/should-I-cite-this-software.md](https://github.com/mr-c/shouldacite/blob/master/should-I-cite-this-software.md)

The current reference is:

[http://dx.doi.org/10.6084/m9.figshare.1425030](http://dx.doi.org/10.6084/m9.figshare.1425030)

> Lindenbaum, Pierre (2015): JVarkit: java-based utilities for Bioinformatics. figshare.
> [http://dx.doi.org/10.6084/m9.figshare.1425030](http://dx.doi.org/10.6084/m9.figshare.1425030)

 
 This program store an array of N=genome-size bytes. Use the java XmX flag to increase your memory if needed.
 
 
 ```
 samtools collate -f -O in.bam  TMP | java -jar jvarkit.jar downsamplebam2cov -R ref.asta
 ```

  
 # See also
 
   * [[Biostar154220]]
  

