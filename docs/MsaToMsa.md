# MsaToMsa

![Last commit](https://img.shields.io/github/last-commit/lindenb/jvarkit.png)

takes a multiple fasta sequence alignement and output fastas with only positions with variation(s).


## Usage


This program is now part of the main `jvarkit` tool. See [jvarkit](JvarkitCentral.md) for compiling.


```
Usage: java -jar dist/jvarkit.jar msa2msa  [options] Files

Usage: msa2msa [options] Files
  Options:
    -h, --help
      print help and exit
    --helpFormat
      What kind of help. One of [usage,markdown,xml].
    -d, --min-diff
      only output positions where there is at least 'x' differences. The first
      Default: 1
    -o, --output
      Output file. Optional . Default: stdout
    -R, --ref, --reference
      name of the sequence that should be considered the reference sequence. 
      Otherwise, use the first sequence
    --skip-no-variant
      skip sequences without mutation (aside the main ref sequence)
      Default: false
    --version
      print version and exit
    --write-positions
      write retained 1-based indexes in that file

```


## Keywords

 * newick
 * alignment
 * fasta



## Creation Date

20261125

## Source code 

[https://github.com/lindenb/jvarkit/tree/master/src/main/java/com/github/lindenb/jvarkit/tools/msa2msa/MsaToMsa.java](https://github.com/lindenb/jvarkit/tree/master/src/main/java/com/github/lindenb/jvarkit/tools/msa2msa/MsaToMsa.java)


## Contribute

- Issue Tracker: [http://github.com/lindenb/jvarkit/issues](http://github.com/lindenb/jvarkit/issues)
- Source Code: [http://github.com/lindenb/jvarkit](http://github.com/lindenb/jvarkit)

## License

The project is licensed under the MIT license.

## Citing

Should you cite **msa2msa** ? [https://github.com/mr-c/shouldacite/blob/master/should-I-cite-this-software.md](https://github.com/mr-c/shouldacite/blob/master/should-I-cite-this-software.md)

The current reference is:

[http://dx.doi.org/10.6084/m9.figshare.1425030](http://dx.doi.org/10.6084/m9.figshare.1425030)

> Lindenbaum, Pierre (2015): JVarkit: java-based utilities for Bioinformatics. figshare.
> [http://dx.doi.org/10.6084/m9.figshare.1425030](http://dx.doi.org/10.6084/m9.figshare.1425030)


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


