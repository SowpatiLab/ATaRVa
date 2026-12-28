# Genotype Usage

## Table of contents

* [Usage](#usage)
* [Required Inputs: Overview and Preprocessing](#required-inputs-overview-and-preprocessing)
* [Advanced options](#advanced-options)
* [Examples](#examples)
* [Output format](#output-format)

## Usage

Run `atarva genotype --help` to see the genotyping options, or `atarva --help`
to list all subcommands.

## Required Inputs: Overview and Preprocessing
`atarva genotype` accepts read alignments and a TR region catalogue of interest and outputs a variant file with genotype information, including the consensus sequence, allele length, and decomposed motifs.

Overview of the ATaRVa workflow:
1. ATaRVa processes the input BAM/CRAM file read-wise, assuming that most long reads span multiple TR loci.
2. After identifying the flank alignments and adjustment of any flanking indels in each read, ATaRVa calculates allele length for a locus across all spanning reads.
3. ATaRVa first uses suitable haplotype groups for prephased input when you specify a tag such as `--haplotag HP`. Otherwise, for diploid loci, it tries nearby informative SNPs, then HDBSCAN clustering based on allele length and edit distance from the reference. Amplicon mode tries KDE before HDBSCAN.
4. It derives consensus allele sequences for each haplotype using partial order alignment, optionally decomposes each TR allele with `--decompose`, and outputs the results in VCF format.

The help message and available options can be accessed using

```bash
$ atarva genotype -h
#  or
$ atarva genotype --help
```
which gives the following output

```
usage: atarva genotype [-h] -f <FILE> -b <FILE> [<FILE> ...] -r <FILE>
                       [-o <FILE>] [--aln-format <STR>]
                       [--contigs CONTIGS [CONTIGS ...]]
                       [--karyotype <STR> [<STR> ...]] [--map-qual <INT>]
                       [--min-reads <INT>] [--max-reads <INT>] [--flank <INT>]
                       [--use-softclip] [--snp-dist <INT>]
                       [--snp-dist-max <INT>] [--snp-count <INT>]
                       [--snp-qual <INT>] [--phased-frac <FLOAT>]
                       [--cluster-frac <FLOAT>] [--hp-stutter-frac <FLOAT>]
                       [--stutter-frac <FLOAT>] [--hp-model <STR>]
                       [--hp-model-loci <INT>] [--haplotag <STR>]
                       [--meth-prob <FLOAT>] [--methviz] [--decompose]
                       [--amplicon] [-t <INT>] [-log] [--detailed] [--strict]
                       [--gvcf] [-v]

Tandem Repeat Genotyper

Required arguments:
  -f <FILE>, --fasta <FILE>
                        input reference fasta file
  -b <FILE> [<FILE> ...], --bam <FILE> [<FILE> ...]
                        coordinate-sorted, indexed alignment files [BAM |
                        CRAM]; convert SAM first
  -r <FILE>, --regions <FILE>
                        bgzipped + tabix-indexed regions file. Prepare: sort
                        with bedtools → bgzip → tabix index
```
The details of required input files are given below:

### Reference genome
#### `-f or --fasta`
**Expects**: *FILE*<br>
**Default**: *None*<br>
The `-f` or `--fasta` option is used to specify the input FASTA file. The corresponding index file (`.fai`) should be in the same directory. ATaRVa uses [pysam](https://github.com/pysam-developers/pysam)'s `FastaFile` parser to read the input FASTA file.

### Alignment file
#### `-b or --bam`
**Expects**: *FILE*<br>
**Default**: *None*<br>
The `-b` or `--bam` option accepts one or more coordinate-sorted alignment files in the same format. BAM is the default. Use `--aln-format cram` for CRAM and convert SAM to sorted BAM before genotyping. Keep the corresponding index file (`.bai` or `.csi` for BAM, `.crai` for CRAM) alongside the alignment file. An alignment file can be sorted and indexed using the following commands:

```bash
# to sort the alignment file
$ samtools sort -o sorted_output.bam input.bam

# to generate .bai index file
$ samtools index -b sorted_output.bam
```

For faster processing, provide an `MD` or `cs` tag, or extended CIGAR (`=/X`). All eligible mismatches in multi-base `X` runs are considered for SNP collection.

- The `cs` tag is generated using the --cs option when aligning reads with the [minimap2](https://github.com/lh3/minimap2) aligner. (`--cs=short` is preferred over `--cs=long`)
- The MD tag can be generated using the --MD option in minimap2.

ATaRVa compares reads with the reference when these annotations are absent. To add MD tags ahead of time, use `samtools calmd`.

```bash
# input: reference genome fasta file & alignment file
# output: an alignment file with MD tag in it

# for generating MD tag
$ samtools calmd -b aln.bam ref.fa > aln_md.bam
$ samtools index aln_md.bam
```
### Region file
#### `-r or --regions`
**Expects**: *FILE*<br>
**Default**: *None*<br>
The `-r` or `--regions` option is used to specify the input TR regions file. ATaRVa requires a sorted, bgzipped BED file of TR repeat regions, along with its corresponding tabix-indexed file. The first four columns are required. The conventional five/six-column catalog layout is:

1. Chromosome name where TR is located
2. Zero-based start position of the TR
3. Exclusive end position of the TR
4. Repeat motif
5. Motif length (conventional; the code calculates motif length from column 4)
6. Locus ID (optional; keep column 5 when providing an ID)

Below is an example of a repeat region BED file. **NOTE: The BED file should either have no header or a header that starts with `#` symbol. The .gz and .tbi files should be in same directory**

| #CHROM | START | END | MOTIF | MOTIF_LEN |
|--------|-------|-----|-------|-----------|
| chr1   | 10000 | 10467 | TAACCC | 6    |
| chr1   | 10481 | 10497 | GCCC | 4      |
| chr2   | 10005 | 10173 | CCCACACACCACA | 13 |
| chr2   | 10174 | 10604 | ACCCTA | 6    |
| chr17  | 60483 | 60491 | AGA    | 3    |

To sort, bgzip, and index the BED file, use the following commands:

#### Sort
```bash
# input: Unsorted bed file
# output: Sorted bed file

# Sorting the BED file using sort
$ sort -k1,1 -k2,2n input.bed > sorted_output.bed
# or using bedtools
$ bedtools sort -i input.bed > sorted_output.bed
```
#### Bgzip
```bash
# input: Sorted bed file
# output: bgzipped bed file

# To keep the original file unchanged and generate separate gz file
$ bgzip -c sorted_output.bed > sorted_output.bed.gz
# or to compress the original file; converts sorted_output.bed to sorted_output.bed.gz
$ bgzip sorted_output.bed
```
#### Index
```bash
# input: bgzipped bed file
# output: tabix indexed file (.tbi)

# tabix is supplied by HTSlib
$ tabix -p bed sorted_output.bed.gz
```

## Advanced options
```
Optional arguments:
  -o <FILE>, --vcf <FILE>
                        output VCF filename; with multiple samples, create a
                        directory (use the filename stem if a suffix is given)
                        [default: {input_bam_stem}.vcf in the working
                        directory]
  --aln-format <STR>    alignment format [bam | cram] [default: bam]; convert
                        SAM to indexed BAM first
  --contigs CONTIGS [CONTIGS ...]
                        contigs to genotype e.g. chr1 chr12 [default: all]
  --karyotype <STR> [<STR> ...]
                        sample karyotypes e.g. XY XX [default: all XX]; skip
                        chromosome Y for XX samples; the number of karyotypes and
                        order must match the --bam order
  --map-qual <INT>      minimum mapping quality [default: 5]
  --min-reads <INT>     minimum read coverage at a locus [default: 10]
  --max-reads <INT>     maximum reads per locus [default: 100; 5000 for
                        amplicon mode]
  --flank <INT>         flank length (bp) to search for insertions [default:
                        10]
  --use-softclip        use softclip information [default: False]
  --snp-dist <INT>      SNPs within this distance from the repeat are used for
                        the first phasing attempt [default: 3000]
  --snp-dist-max <INT>  if the first attempt fails, phasing is retried with
                        SNPs within this wider distance (0 = no retry)
                        [default: 8000]
  --snp-count <INT>     number of SNPs for phasing [default: 3]
  --snp-qual <INT>      min base quality at SNP position [default: 20]
  --phased-frac <FLOAT>
                        min fraction of total spanning reads that are phased
                        [default: 0.6]
  --cluster-frac <FLOAT>
                        minimum fraction of spanning reads supporting each
                        cluster [default: 0.2]
  --hp-stutter-frac <FLOAT>
                        homopolymers, length-based calls: a second allele 1 bp
                        from the main one needs at least this fraction of the
                        clustered reads, else it is treated as stutter (0 =
                        off) [default: 0.30]
  --stutter-frac <FLOAT>
                        other motifs, length-based calls: a second allele 1 bp
                        or one repeat unit from the main one needs at least
                        this fraction of the clustered reads, else it is
                        treated as stutter (0 = off) [default: 0.25]
  --hp-model <STR>      homopolymer length errors [auto | off]: auto learns
                        them from the sample before genotyping; off skips this
                        step [default: auto]
  --hp-model-loci <INT>
                        number of reference homopolymers to learn from with
                        --hp-model auto (at least 1000) [default: 10000]
  --haplotag <STR>      haplotag for phasing e.g. HP [default: None]
  --meth-prob <FLOAT>   min methylation probability [default: 0.5]
  --methviz             write methylation-encoded sequence to VCF [default:
                        False]
  --decompose           write motif-decomposed sequence to VCF
  --amplicon            genotype mode for target-amplified high depth
                        sequencing of pathogenic regions. This mode first uses
                        KDE modeling for genotyping [default: False]
  -t <INT>, --threads <INT>
                        number of worker processes [default: 1]
  --mem <GB>            Total RAM allocated to this job in decimal GB. Leave
                        room for the OS and stay within any job limit.
                        Minimum: 0.48 GB per thread + 1 GB for POA. Example:
                        --threads 8 --mem 12 leaves 8.16 GB for POA. For 50
                        equal-length reads per allele, POA budgets of 1, 4 and
                        9 GB support full alignment of about 1, 2 and 3 kb per
                        read, respectively. For longer alleles, ATaRVa may use
                        a subset of reads or majority consensus, which can
                        reduce accuracy. [default: 8 GiB per-allele POA
                        cutoff]
  -log, --debug-mode    write locus diagnostics to <output_stem>_debug.log.gz and
                        allele-length histograms to the VCF
  --detailed            write per-read allele, methylation, and strand
                        information to <output_stem>_reads.tsv.gz
  --strict              retain catalog boundaries; set FV=1 when a flanking
                        insertion would extend the allele [default: False]
  --gvcf                gvcf mode: write gVCF output. Include all loci from
                        the reference catalog in the VCF. [Default: False]
  -v, --version         show program's version number and exit
```

<div align=center>
  <img src="../lib/workflow.png" alt="Command-driven workflow" width="700"/>
  <p><i>Workflow of Commands </i></p>
</div>

The details of each option are given below:

### `--aln-format`
**Expects**: *STRING*<br>
**Default**: *bam*<br>
This option sets the format of the alignment file. The default format is BAM. Specify `cram` for CRAM or `bam` for BAM. Convert SAM to sorted, indexed BAM before genotyping.

### `--use-softclip`
**Expects**: *BOOLEAN*<br>
**Default**: *False*<br>
Enables softclipped portions and supplementary alignments during genotyping. Amplicon mode also enables this processing automatically.

### `--contigs`
**Expects**: *STRING*<br>
**Default**: *None*<br>
Select chromosomes for genotyping with `--contigs`, for example `--contigs chr1 chr12 chr22`. Each requested contig must exist in the repeat catalog's tabix index. If you omit the option, ATaRVa processes all contigs in the catalog.

### `--karyotype`
**Expects**: *STRING*<br>
**Default**: *XX*<br>
Supply one `XX` or `XY` value per alignment file, in the same order as `--bam`. For `XY` samples, contigs named `X`, `Y`, `chrX`, or `chrY`, `chrX_*` or `chrY_*` are treated as haploid during length genotyping.

For `XX` samples, ATaRVa omits chromosome Y records, including in gVCF output and when Y is selected with `--contigs`. It recognizes `Y`, `chrY`, names beginning with `chrY_` or `Y_`. Matching is case-insensitive.

### `--map-qual`
**Expects**: *INTEGER*<br>
**Default**: *5*<br>
Minimum mapping quality for the reads to be considered. All reads with a mapping quality below the specified value will be excluded during genotyping.

### `--min-reads`
**Expects**: *INTEGER*<br>
**Default**: *10*<br>
Minimum spanning read count required for genotyping. Encountered loci below this threshold receive missing genotype fields and `FILTER=LESS_READS`. Unencountered loci are included with `--gvcf`.

### `--max-reads`
**Expects**: *INTEGER*<br>
**Default**: *100*<br>
The default is 100 reads, or 5000 with `--amplicon`. This is the maximum number of supporting reads retained per locus. If the number of reads exceeds this limit, only this specified number of reads will be used for genotyping the locus.

### `--flank`
**Expects**: *INTEGER*<br>
**Default**: *10*<br>
The number of bases beside the catalog interval to search for insertions that may belong to the repeat. The default is 10 in both standard and amplicon modes.

### `--snp-dist`
**Expects**: *INTEGER*<br>
**Default**: *3000*<br>
Distance (bp) from the flanks of the repeat locus within which SNPs are used for the first phasing attempt. If the locus cannot be phased with these SNPs, phasing is retried with the wider `--snp-dist-max` window.

### `--snp-dist-max`
**Expects**: *INTEGER*<br>
**Default**: *8000*<br>
Distance (bp) from the flanks of the repeat locus for the second phasing attempt, used only when the first attempt with `--snp-dist` fails. Long reads often reach heterozygous SNPs beyond `--snp-dist`. A retry that splits a homopolymer into two alleles 1 bp apart is discarded (on SNP-phased reads such splits are mostly sequencing noise) and the locus is genotyped by allele length instead. `0`, or any value not larger than `--snp-dist`, disables the retry.

### `--snp-count`
**Expects**: *INTEGER*<br>
**Default**: *3*<br>
Maximum number of SNPs to be used for read clustering and phasing.

### `--snp-qual`
**Expects**: *INTEGER*<br>
**Default**: *20*<br>
Minimum Q value of the SNPs to be used for phasing.

SNP evidence near insertions and deletions is excluded consistently across
CIGAR, MD, and `cs` parsing, for both alternate and reference support. The
indel exclusion range is currently fixed at 3 reference bases and is not a
command-line option. For an insertion at position `p`, positions `p-3` through
`p+3` are excluded; for a deletion of length `L`, positions `p-3` through
`p+L+3` are excluded (inclusive, clipped at reference position zero). The
complete mask is built before SNP collection, so it applies on both sides
of each indel. Repeat-locus exclusions and base-quality filtering also apply.

### `--phased-frac`
**Expects**: *FLOAT*<br>
**Default**: *0.6*<br>
Minimum combined fraction of supporting reads assigned to the two phased clusters.

### `--cluster-frac`
**Expects**: *FLOAT*<br>
**Default**: *0.2*<br>
Minimum fraction of spanning reads supporting each cluster when validating SNP/HDBSCAN clustering. The parser default is 0.2 in both modes. KDE applies separate internal cutoffs, including a 0.15 cluster fraction; it does not use this option for every cutoff.

### `--hp-stutter-frac`
**Expects**: *FLOAT*<br>
**Default**: *0.30*<br>
Applies to homopolymer loci genotyped by allele length (no SNP phasing). Not used at diploid loci when `--hp-model` has learned error rates, because those decide instead. When the two length clusters' most frequent lengths differ by 1 bp and the smaller cluster holds less than this fraction of the clustered reads, the smaller cluster is treated as stutter and the locus is called homozygous for the larger cluster. Clusters below `--cluster-frac` are already treated this way, so values at or below it have no effect. `0` turns the rule off.

### `--stutter-frac`
**Expects**: *FLOAT*<br>
**Default**: *0.25*<br>
Same rule as `--hp-stutter-frac` for all other motifs: applies when the two clusters' most frequent lengths differ by 1 bp or by one repeat unit. `0` turns the rule off.

### `--hp-model`
**Expects**: *STRING*<br>
**Default**: *auto*<br>
`auto` learns how often this sample's reads get homopolymer lengths wrong, separately for A/T and C/G and for each length range, before genotyping starts. It uses reference homopolymers of at least 7 bp spread over the genome; `--threads` and `--contigs` do not change the result. If the BAM covers only small regions, homopolymers near the catalog loci are used instead. With fewer than 1,000 usable homopolymers a warning is printed, and with fewer than 100 nothing is learned. The step is skipped with `--amplicon` and when the catalog has no homopolymers.

At diploid homopolymers, these rates decide the allele lengths and whether there are one or two. Where SNPs separate the reads, small differences between the two haplotypes are accepted. Where they do not, two lengths are reported only if they explain the reads much better than one (about 400 times), so some real heterozygous loci with alleles 1 bp apart are reported as homozygous. ATaRVa still builds a consensus sequence for each allele, then adds or removes bases in its longest run of the repeat base to match the chosen length. If the repeat is interrupted by other bases, the expected errors of all its runs of at least 5 bp are added up. Other motifs, haploid loci and loci phased with `--haplotag` are not affected.

The learned rates are written to the VCF header (`##hp_model` and `##hp_model_rates`). Use `off` for the previous behaviour, where the allele length is the length of the consensus sequence.

### `--hp-model-loci`
**Expects**: *INTEGER*<br>
**Default**: *10000*<br>
Number of reference homopolymers to learn from with `--hp-model auto`; at least 1,000. More loci take proportionally longer.

### `--haplotag`
**Expects**: *STRING*<br>
**Default**: *None*<br>
Specify the input haplotype tag, e.g. `--haplotag HP`. Haplotag phasing requires both haplotype groups, one observed PS value, and at most 15% untagged reads; otherwise ATaRVa uses its fallback methods. XY karyotypes treat X/Y loci as haploid and use a dedicated length-genotyping path.
<div align=center>
  <img src="../lib/haplotag.png" alt="HP clustering" width="500"/>
  <p><i>Haplotag based clustering of reads</i></p>
</div>

### `--meth-prob`
**Expects**: *FLOAT*<br>
**Default**: *0.5*<br>
Threshold for classifying methylated calls. The complementary threshold `1 - meth_prob` classifies unmethylated calls; calls between these thresholds are excluded from the per-read methylation fraction.

### `--methviz`
**Default**: *False*<br>
Calculates site-level methylation levels for CG bases(5mC) within the repeat region and writes them as a base64-encoded MV tag in the VCF SAMPLE column.

### `--decompose`
**Default**: *False*<br>
Decomposes called allele sequences into repeat blocks and intervening sequence.
Each reported repeat block represents consecutive copies of a motif;
interruptions can occur between blocks, rather than being counted as part of
a perfect repeat. This helps describe the structure of an allele, not just
its overall length.
<div align=center>
  <img src="../lib/MD.png" alt="Motif decomposition" width="500"/>
  <p><i>Overview of TR motif decomposition </i></p>
</div>
<br>
See [Output format](#output-format) for details.

### `--amplicon`
**Default**: *False*<br>
Mode for amplified targeted data. It tries KDE before HDBSCAN if SNP-based phasing fails. The default `--max-reads` is 5000 and `--flank` remains 10. Softclip processing is enabled automatically.

### `--strict`
**Default**: *False*<br>
Keeps the catalog boundaries instead of extending the allele to include matching flanking insertions. A proposed insertion extension sets `FV=1`; this is not a general flag for every possible flanking variant.

### `--gvcf`
**Default**: *False*<br>
Includes every catalog locus on selected contigs. Uncovered loci have missing GT, `DP=0`, and `FILTER=FAIL`. An empty indexed BAM produces such records for all selected loci; without this flag its VCF is header-only.

### `-t or --threads`
**Expects**: *INTEGER*<br>
**Default**: *1*<br>
Number of worker processes. Overlapping loci are kept together, so some workers may have empty chunks.

### `--mem`

Specify the RAM allocated to this job in decimal GB (1 GB = 1,000,000,000 bytes). Leave room for the OS and other applications and stay within any scheduler allocation. On a 16 GB machine, for example, `--threads 8 --mem 12` leaves 4 GB for other uses and 8.16 GB for POA.

**Minimum** = `0.48 × requested threads + 1` GB. If less than 1 GB remains for POA, ATaRVa exits before checking input files and reports the minimum budget and currently available machine RAM. The machine reading can exceed a job allocation and does not affect consensus selection.

For 50 equal-length sequences retained per allele, the estimated full abPOA limits are as follows.

| POA budget | Minimum `--mem` with 8 threads for this budget | Length per sequence |
|---:|---:|---:|
| 1 GB | 4.84 GB | 1 kb |
| 4 GB | 7.84 GB | 2 kb |
| 9 GB | 12.84 GB | 3 kb |

The estimate in bytes is `20 × longest sequence length × sum of sequence lengths`, with lengths in bases. Longer alleles or more reads can trigger subset alignment or majority consensus, which may reduce consensus accuracy.

ATaRVa subtracts 480 MB per worker for buffered read, locus, SNP, and other worker data. The remaining memory is the sample-wide POA budget. An abPOA alignment can run concurrently if its estimate fits within one worker's equal share. A larger alignment takes the shared alignment lock and waits for running POAs to finish before using up to the sample-wide budget. Temporary aligners release their buffers before another POA can use that memory.

If all reads in an allele group exceed the sample-wide POA budget, ATaRVa acquires exclusive access before selecting a subset centered on the median length after outlier filtering. It aligns the subset within the fixed sample-wide budget. If fewer than two reads fit, it uses a majority consensus from reads of the selected median length. The worker count, memory input, and retained reads determine which consensus method is used independently of worker timing.

The worker allowance and POA allocations are estimates. The scheduler or operating system controls the job's actual memory limit. Omitting `--mem` uses the default 8 GiB per-allele POA cutoff.

### `--debug-mode` or `-log`
**Default**: *False*<br>
Writes `<output_stem>_debug.log.gz` with per-locus diagnostics, a separate section for skipped soft clips, and a sample summary. A new run replaces the previous log. The `Elapsed time` label in console output reports wall-clock seconds. For section definitions and commands to read the compressed file, see the [debug log guide](debug_log.md).

Adds the `RAL` and `RAF` FORMAT fields to the VCF with read allele-length histograms for each locus.

### `--detailed`
**Default**: *False*<br>
Writes a gzip-compressed TSV to `<output_stem>_reads.tsv.gz`. This is the current
per-read reporting flag. The former `--read-level` / `-rl` spellings are not accepted.
Motif decomposition in this report is computed even without the VCF `--decompose` flag.

| Column | Meaning |
|--------|---------|
| CHROM, START, END, MOTIF | Catalog locus, with zero-based start and exclusive end. |
| READ_ID | Input read name. |
| HAPLOTAG | Assigned label `H1`, `H2`, or `OL` (outlier/unclustered), rather than the raw HP tag. |
| ALLELE, LENGTH | Per-read repeat sequence and its length in bases. |
| DS | Per-read motif decomposition. |
| MA | Mean raw CpG methylation probability, using `(ML + 1) / 256`, rounded to two decimal places; `.` when unavailable. This differs from VCF MA's classified methylation fraction. |
| MV | Encoded raw CpG methylation scores for this read; `.` when unavailable. |
| STRAND | `+` or `-` from the alignment orientation. |

### `-v or --version`
Prints the version info of ATaRVa.

## Examples
The following examples assume the input reference genome is in `FASTA` format and is named ref.fa, the alignment file is in `BAM` format and is named input.bam, and the TR regions file is in `BED` format and is named regions.bed.gz.

### Basic usage
To run ATaRVa with default parameters, use the following command:
```bash
$ atarva genotype -f ref.fa --bam input.bam -r regions.bed.gz
```
### With karyotype
To run ATaRVa with sex chromosome karyotype, use the following command:
```bash
$ atarva genotype -f ref.fa --bam input.bam -r regions.bed.gz --karyotype XY
```
With multiple bams:
```bash
$ atarva genotype -f ref.fa --bam input1.bam input2.bam -r regions.bed.gz --karyotype XY XX
```
### With haplotag
To run ATaRVa on haplotagged alignment file, use the following command:
```bash
$ atarva genotype -f ref.fa --bam input.bam -r regions.bed.gz --haplotag HP
```
### With amplicon
To run ATaRVa on targeted sequencing file, use the following command:
```bash
$ atarva genotype -f ref.fa --bam input.bam -r regions.bed.gz --amplicon
```
### Stringent parameter usage
To run ATaRVa with stringent parameters, use the following command:
```bash
$ atarva genotype --map-qual 30 --snp-count 5 --snp-qual 25 --min-reads 20 -t 32 -f ref.fa --bam input.bam -r regions.bed.gz
# Use up to five heterozygous SNPs when phasing by SNPs.
```
### Genotyping TRs from specific chromosome/s
To genotype TRs from specific chromosomes only, run ATaRVa with the following command:
```bash
$ atarva genotype --contigs chr9 chr15 chr17 chrX -t 32 -f ref.fa --bam input.bam -r regions.bed.gz
```
### For input alignment file other than `bam`
```bash
# input cram file
$ atarva genotype --aln-format cram -f ref.fa --bam input.cram -r regions.bed.gz

# convert SAM before regional fetching
$ samtools sort -o input_sorted.bam input.sam
$ samtools index input_sorted.bam
$ atarva genotype -f ref.fa --bam input_sorted.bam -r regions.bed.gz
```
### Detailed report and debug log

```bash
atarva genotype -f ref.fa -b input.bam -r regions.bed.gz -o sample.vcf --detailed --debug-mode --decompose --methviz >run.log 2>&1
```

This writes `sample.vcf`, `sample_reads.tsv.gz`, `sample_debug.log.gz`, and the
combined console log `run.log`.

For container builds and data-mount examples, see the
[Docker installation instructions](../README.md#docker-installation).
When the reference and alignments are in different host directories, mount
both and use their container paths in `-f`, `-b`, `-r`, and `-o`. The host
directory mounted at `/data` receives outputs written under `/data`.

## Output format

### `-o or --vcf`
**Expects**: *OUTPUT PATH*<br>
Without `-o`, each input alignment produces a VCF in the working directory named
after the alignment's filename stem, such as `input.vcf` for `input.bam`. With
multiple input alignments, `-o` selects a directory. A filename such as
`results.vcf` becomes `results/`. Existing directories keep their names.
Input filename stems must be unique to prevent sample output collisions.
Duplicate stems are rejected before writing outputs.

```bash
atarva genotype -f ref.fa -b first.bam second.bam -r regions.bed.gz -o results/
```

This creates `results/` if needed and writes `results/first.vcf` and
`results/second.vcf`, plus corresponding `_reads.tsv.gz` and `_debug.log.gz` files
when requested. For one input, use an existing directory or end the output
path with a slash to select a directory. Genotype VCFs are plain text. See
the [merge guide](merge_usage.md#input-requirements) for compression and indexing.

ATaRVa writes one sample per VCF. The header version is supplied by the installed pysam/HTSlib build. The
[VCF specification](https://github.com/samtools/hts-specs) describes the
general format. ATaRVa-specific fields are described below.

### Record columns

| Field | Description |
|-------|-------------|
| CHROM | Chromosome containing the repeat region. |
| POS | One-based start position of the repeat region: catalog `START` + 1. |
| ID | Always `.`. A catalog locus ID is instead recorded in INFO `ID`. |
| REF | Reference sequence fetched for the catalog interval. |
| ALT | Full sequence of each called alternate (non-reference) allele. `.` indicates a reference or missing call. `<DEL>` indicates a deletion of the entire repeat locus for that allele. |
| QUAL | Set to `.` (missing); no calculated genotype quality. |
| FILTER | `PASS` for a successful call; `LESS_READS` for insufficient read depth; or `FAIL` for an unencountered locus. |
| INFO | Locus-level annotations. |
| FORMAT | Colon-separated sample field names. |
| SAMPLE | Colon-separated values corresponding to the FORMAT fields. |

Failed records contain missing genotype values and a read depth when available.
Use `--gvcf` to include ungenotyped catalog loci. Failed records can also
appear without `--gvcf`.

### INFO fields

| INFO | Description |
|------|-------------|
| AC | How many times each ALT allele appears in the sample’s genotype, in the same order as the ALT alleles. Omitted when ALT is `.`. |
| AN | Total number of alleles called in the sample’s genotype. |
| MOTIF | Repeat motif from the catalog. |
| START | Zero-based catalog start position. |
| END | Catalog end position, the exclusive end of the BED interval. |
| ID | Optional locus ID from the catalog. Uncovered records and loci without an ID use `.`. |
| REFCN | Reference interval length divided by catalog motif length, rounded down to an integer. |

### FORMAT fields

`.` indicates a missing value. Multiple values are separated by commas.

| FORMAT | Description |
|--------|-------------|
| GT | Called genotype. |
| AL | Length in bases of each called allele. `<DEL>` is assigned length `0`. |
| CN | Allele length divided by the catalog motif length, rounded down to the nearest integer. |
| LPM | Motif of the longest pure repeat segment found in the decomposition. See [motif decomposition](#motif-decomposition-longest-pure-motif-lpm-and-longest-pure-segment-lps). |
| LPS | Longest Pure Segment: number of consecutive, perfect copies of the LPM motif. See [motif decomposition](#motif-decomposition-longest-pure-motif-lpm-and-longest-pure-segment-lps). |
| AR | Lower and upper allele-length bounds for each read cluster, formatted as `lower-upper`. Bounds are calculated from the 2.5th and 97.5th percentiles and rounded. |
| SD | Number of reads supporting each haplogroup or cluster. |
| DP | Number of supporting spanning reads at the locus. |
| SN | Number of SNPs selected for SNP-based phasing. |
| SQ | Maximum Phred base quality among alternate observations at each SNP counted in SN. |
| MA | Mean of the per-read methylation averages for reads with methylation information in the haplogroup, rounded to two decimal places. |
| MR | Number of haplogroup reads with methylation information used for MA. |
| DS | Motif-decomposed representation of each allele sequence called in the sample. This can include the reference allele if called. See [motif decomposition](#motif-decomposition-longest-pure-motif-lpm-and-longest-pure-segment-lps). |
| MV | Encoded per-CpG methylation information for visualization, when `--methviz` is enabled and information is available. |
| OL | Hyphen-separated read allele lengths outside the cluster's AR bounds, followed where available by lengths of unphased reads. Groups are comma-separated. |
| FV | `1` in strict mode when a matching flanking insertion would extend the allele; otherwise `0`. |
| PS | Phase set from input read tags for a haplotag-phased call. Valid values are nonnegative 32-bit integers. |
| RAL | Debug-only distinct read allele lengths in base pairs, sorted within each group. |
| RAF | Debug-only read counts corresponding to the lengths in RAL, in the same order. |

`RAL` and `RAF` use commas between groups in H1, H2, unassigned order and hyphens between entries within each group. For example, if FORMAT ends in `RAL:RAF`, the sample values `30-33,42,27:2-5,6,1` report two H1 reads at 30 bp and five at 33 bp, six H2 reads at 42 bp, and one unassigned read at 27 bp.

A dot marks an empty group. A call with one supporting read group uses H1. If low depth prevents genotyping, retained reads go in the unassigned group. Their lengths come from the aligned repeat interval when the tool skips flank processing. An uncovered locus reports a single dot in each field. Histograms cover the reads retained at the locus after read filtering and the depth cap.


### Motif decomposition, Longest Pure Motif (LPM) and Longest Pure Segment (LPS)

With `--decompose`, ATaRVa decomposes called allele sequences into repeat
segments and intervening sequence. A repeat segment is represented as
`(motif)copy_count`, where the count is of consecutive, perfect copies.
The allele as a whole can contain interruptions or different repeat motifs:
these are represented as separate segments, separated by hyphens, rather
than counted within one uninterrupted run. For example, the sequence ACACACTACAC would be
decomposed as `(AC)3-T-(AC)2` with the interruption `T` between two
blocks of the same motif. Its longest pure segment is `(AC)3`, so `LPM=AC`
and `LPS=3`, not 5. LPS does not combine repeat copies across the
interruption.

The implementation chooses the decomposed repeat segment with the greatest
length in bases (motif length multiplied by copy count), not necessarily the
largest copy count. If equally long segments tie, it prefers one whose motif
is a cyclic rotation of the catalog motif; otherwise it takes the first
longest segment. A selected motif that is a cyclic rotation of the catalog
motif is reported as the catalog motif. If there are no decomposed repeat
segments, the implementation reports the catalog motif and counts its longest
exact contiguous run in the undecomposed sequence, which can be zero.
