# con-hi

“Con-hi” means “**con**sensus-**hi**ghlighter”.

Latest version is `4.3.a` (2026-12-15 edition).

## Description

This program annotates low-coverage and high-coverage regions of sequences in fasta format using read mapping in BAM format.

### Input

1. Target sequence(s) in fasta format.
2. Read mapping in a **sorted** BAM file.
3. Coverage threshold(s) for searching low-coverage and high-coverage regions.

### Output

- A GenBank or BED file with annotated low-coverage and high-coverage regions.

## Dependencies

- [Python](https://www.python.org/downloads/) 3.6 or later.
- [Biopython](https://biopython.org/) package.
- [samtools](https://github.com/samtools/samtools) 1.13 or later is recommended. Versions from 1.11 to 1.12 are acceptable, but might calculate coverage inaccurately.

You can install Biopython with following command:
```bash
pip3 install biopython
```

You can install samtools by downloading latest release from [samtools page](https://github.com/samtools/samtools) on github. Then follow instrunctions in downloaded INSTALL file.

## Usage

Basic usage is:
```bash
./con-hi.py -f <TARGET_FASTA> -b <MAPPING_BAM>
```

You can specify custom coverage theshold(s) by passing comma-separated list of thresholds with options `-c`, `-C`, `-X` and `-x`. For example, following command will annotate:

- regions with coverage below 25 and all regions below 55 (and also with zero coverage);

- regions with coverage greater than 1.5×*M* and greater than 2.0×*M*, where *M* is median coverage.

```
./con-hi.py \
    -f my_sequence.fasta -b my_mapping.sorted.bam \
    -c 25,55 -X 1.5,2.0
```

### Options

```
-f or --target-fasta: *
    File of target sequence(s) in fasta format.

-b or --bam: *
    Sorted BAM file which contains mapping on target sequence(s).

-o or --outfile:
    Output file.
    Deault value: 'highlighted_sequence.gbk'.

-O or --output-format:
    Output format: `genbank` or `bed`.
    Default: `genbank`.

-r or --target-seq-ids:
    Comma-separated list of target sequence IDs to process.
    Examples: "seq_1" or "seq_1,seq_9,seq_12".
    Dasta sequence id is the part of its header before the first space.
    Default: process all target sequences.

-c or --lower-coverage-thresholds:
    Comma-separated list of lower coverage threshold(s).
    To annotate regions with coverage < c.
    Default: 10.
    To disable it, specify "-c off", and low-coverage regions won't be annotated.

-C or --upper-coverage-thresholds:
    Comma-separated list of upper coverage threshold(s).
    To annotate regions with coverage > C.
    Default: 500.
    To disable it, specify "-C off", and high-coverage regions won't be annotated.

-x or --lower-coverage-coefficients:
    Comma-separated list of coverage coefficient(s).
    To annotate regions with coverage < 0.5×M,
      where M is median coverage, specify "-x 0.5".
    Default: 0.2.
    To disable it, specify "-x off", and these low-coverage regions won't be annotated.

-X or --upper-coverage-coefficients:
    Comma-separated list of coverage coefficient(s).
    To annotate regions with coverage > 1.7×M,
      where M is median coverage, specify "-X 1.7".
    Default: 2.0.
    To disable it, specify "-X off", and high-coverage regions won't be annotated.

-n or --no-zero-output:
    Disable annotation of zero-coverage regions.
    Disabled by default.

-j or --jump-thresholds:
    Comma-separated list of coverage jump threshold(s).
    To annotate positions where |cov[i] - cov[i+s]| > j,
      specify "-j 50" (or multiple values: "-j 50,75").
    The distance s is set by "-s" (see below).
    Default: 50.
    To disable it, specify "-j off".

-s or --jump-step:
    Distance between compared coverage positions when searching
      for coverage jumps: |cov[i] - cov[i+s]| > j.
    Must be int >= 1.
    Default: 1 (compare adjacent positions).

-l or --min-feature-len:
    Minimum length of a feature to output. Must be int >= 0.
    Default: 5 bp.

--circular:
    Target sequence in curcular. Affects only corresponding GenBank field.
    Disabled by default.
    
--organism:
    Organism name. Affects only corresponding GenBank field.
    If it contains spaces, surround it with quotes (see Example 4).
    Empty by default.

-k or --keep-temp-cov-file:
    Don't delete temporary TSV file "coverages.tsv" after work of the program.
    The program creates this file in the same directory where the "-o" file is located.
    Default behaviour is to delete this file afterwards.

--tmpdir:
    Directory for temporary coverage file(s).
    Default: directory of the "-o" file.

-t or --threads:
    Total number of threads that `samtools depth` may use.
    Values greater than 1 are passed to samtools as `-@` (value - 1),
    since the samtools option `-@` accepts number of additional threads.
    With the default value, no `-@` option is passed at all,
    letting samtools use its own default value.
    Must be int >= 1 and must not exceed the number of threads available on the machine.
    Default: 1.
```
\* - mandatory option


## Examples

### Example 1. Basic usage

Annotate file `my_sequence.fasta` with default parameters according to mapping from file `my_mapping.sorted.bam`:

```
./con-hi.py -f my_sequence.fasta -b my_mapping.sorted.bam
```

### Example 2. How to use `-c` and `-C` options

Annotate regions with coverage below 25, fragments with coverages below 50 and regions with zero coverages:

```bash
./con-hi.py -f my_sequence.fasta -b my_mapping.sorted.bam -c 25,50
```

Annotate regions with coverage above 25 and fragments with coverages above 50:

```bash
./con-hi.py -f my_sequence.fasta -b my_mapping.sorted.bam -C 25,50
```

### Example 3. How to use options `-c`, `-n`

Annotate regions with coverage below 25, fragments with coverages below 50. Disable annotation of zero coverage regions:

```
./con-hi.py -f my_sequence.fasta -b my_mapping.sorted.bam -c 25,50 -n
```

### Example 4. How to use options `--circular`, `--organism`

Specify the name of the organism for output file. The sequence is circular:

```bash
./con-hi.py -f my_sequence.fasta -b my_mapping.sorted.bam \
    --circular --organism "Serratia marcescens"
```

### Example 5. How to turn off annotation of low-coverage regions (`-c off`) and use `-X` options

Disable annotation of low-coverage regions (`-c off`). Annotate high-coverage regions with coverage above 1.7×*M* and above 2.4×*M* (where *M* is median coverage) using `-X` option:

```bash
./con-hi.py -f my_sequence.fasta -b my_mapping.sorted.bam \
    -c off -X 1.7,2.4
```

### Example 6. How to use `-r` option

Target file `my_sequences.fasta` contains the following sequences:

1) a prokaryotic chromosome (sequence id `chr`);

2) one high-copy plasmid (sequence id `plasmid_H1`);

3) two low-copy plasmids (sequence ids `plasmid_L1` and `plasmid_L2`).

One might expect that the more copies a replicon has the higher is its read coverage. Use coverage threshold of 20 for the chromosome, 50 for the high-copy plasmid, and 5 for low-copy plasmids:

```bash
./con-hi.py -f my_sequences.fasta -b my_mapping.sorted.bam \
    -r chr \
    -c 20

./con-hi.py -f my_sequences.fasta -b my_mapping.sorted.bam \
    -r plasmid_H1 \
    -c 50

./con-hi.py -f my_sequences.fasta -b my_mapping.sorted.bam \
    -r plasmid_L1,plasmid_L2 \
    -c 5
```

### Example 7. How to use `-O` option

Output results in BED format instead of GenBank:

```bash
./con-hi.py -f my_sequence.fasta -b my_mapping.sorted.bam -O bed
```

### Example 8. How to use `-t` option

Let `samtools depth` count coverage using up to 4 (1 + 3 *additional)* threads in total:

```bash
./con-hi.py -f my_sequence.fasta -b my_mapping.sorted.bam -t 3
```

### Example 9. How to use `-x` option

Annotate regions with coverage below 0.5×*M*, where *M* is median coverage:

```bash
./con-hi.py -f my_sequence.fasta -b my_mapping.sorted.bam -x 0.5
```

### Example 10. How to use `-j` and `-s` options

Annotate coverage jumps where *|cov<sub>i</sub> - cov<sub>i+s</sub>| > j* with `j = 50` and `j = 75`, comparing positions 2 positions apart (`s = 2`):

```bash
python3 /mnt/cager-beast/hdd.2/tmp/praktika_122026/con-hi/con-hi/con-hi.py \
  -f /mnt/cager-beast/m.2.2/Help_fellows/MurAnia/pKR28_repA/ref_seqs/ncbi_dataset/data/GCF_031582985.1/GCF_031582985.1_ASM3158298v1_genomic.fna \
  -b /mnt/cager-beast/m.2.2/Help_fellows/MurAnia/pKR28_repA/bam/GCF_031582985.1_SRR25936445.srt.bam \
  -o /mnt/cager-beast/hdd.2/tmp/praktika_122026/con-hi/tmp/ooo.gbk \
  -j 50,75 \
  -s 2
```
