# Tamatr - Tool for Aggregating & Merging ATaRVa TR VCFs

<p align=center>
  <img src="../lib/Tamatr_logo.png" alt="Tamatr logo" width="200"/>
</p>

`atarva merge` combines single-sample ATaRVa VCFs from the same repeat catalog
into a BGZF-compressed cohort VCF. It uses pysam for indexed access and NumPy
for consensus calculations. `--threads` controls worker processes.

## Input requirements

- `-i` / `--vcfs` requires one or more bgzipped, tabix-indexed VCF paths, with
  distinct sample names and matching FORMAT layouts. A text file of paths is
  not accepted as a VCF input.
- `-r` / `--regions` is the sorted, bgzipped, tabix-indexed repeat catalog.
- `-f` / `--fasta` is the matching indexed reference FASTA.
- `-o` / `--out` is required. There is no default output filename.

The catalog defines merge ranges and supplies missing loci; it is not a
strict whitelist of every VCF record within those ranges. Use inputs from
the same catalog rather than relying on `-r` to remove arbitrary extra loci.

Prepare a plain genotype VCF for merging with:

```bash
bgzip -c sample.vcf > sample.vcf.gz
tabix -p vcf sample.vcf.gz
```

## Usage

```
usage: atarva merge [-h] -i <FILE> [<FILE> ...] -r <FILE> -f <FILE> -o <FILE>
                    [--contigs CONTIGS [CONTIGS ...]]
                    [--format-keys <STR> [<STR> ...]] [--length-based]
                    [--gvcf] [-t <INT>]

Merge ATaRVa VCF files

Required arguments:
  -i <FILE> [<FILE> ...], --vcfs <FILE> [<FILE> ...]
                        bgzipped, tabix-indexed single-sample ATaRVa VCF files
                        to merge
  -r <FILE>, --regions <FILE>
                        bgzipped + tabix-indexed regions file. Prepare: sort
                        with bedtools→ bgzip → tabix index. Include with
                        reference fasta file.
  -f <FILE>, --fasta <FILE>
                        input reference fasta file. Required with the regions
                        catalog. Prepare: samtools faidx.
  -o <FILE>, --out <FILE>
                        output bgzipped VCF path; .gz is appended if absent
                        and a tabix index is created

Optional arguments:
  --contigs CONTIGS [CONTIGS ...]
                        contigs to merge [default: contigs present in input
                        VCF indexes]; see usage guide for current list-option
                        limitation
  --format-keys <STR> [<STR> ...]
                        FORMAT keys to keep in output. GT is by default part
                        of the output. (default:
                        GT,AL,CN,LPM,LPS,AR,SD,DP,SN,SQ,MA,MR,DS,MV,OL,FV,PS).
                        See usage guide for current list-option limitation.
  --length-based        Merge genotypes based on their lengths instead of
                        their sequence. Please note that this option leads to
                        loss of sequence information of individual alleles as
                        a consensus is generated for alleles of the same
                        length. (default: False)
  --gvcf                include catalog loci absent from all inputs on the
                        selected contigs [default: False]
  -t <INT>, --threads <INT>
                        number of worker processes [default: 1]
```

Output is BGZF-compressed VCF. If `-o` does not end in `gz`, `.gz` is appended;
for example, `-o cohort.vcf` creates `cohort.vcf.gz` and its `.tbi` index.

Without `--contigs`, contigs come from the input VCF indexes. `--gvcf` adds
missing-genotype records for catalog loci absent from all inputs on those
selected contigs. A sample without a record at a merged locus receives
missing FORMAT values.

By default, alternate alleles are merged by sequence. `--length-based`
groups equal-length alleles and produces a consensus for each length,
losing differences between the individual sequences.

## Examples

### Basic merge

```bash
atarva merge -i file1.vcf.gz file2.vcf.gz -r regions.bed.gz -f ref.fa -o cohort.vcf.gz
```

### Multiple workers and missing catalog loci

```bash
atarva merge -i file1.vcf.gz file2.vcf.gz -r regions.bed.gz -f ref.fa -o cohort.vcf.gz -t 4 --gvcf
```

## Current implementation limitations

- Explicit `--contigs` and `--format-keys` values currently raise
  `AttributeError`: the parser creates lists but execution expects strings.
  Comma-separated tokens do not avoid this mismatch. Omit these overrides
  until their implementation is corrected; default merging retains the
  ATaRVa FORMAT fields shown in the help.
- Contigs missing from every input VCF index are not processed by default,
  including with `--gvcf`. The broken `--contigs` override currently prevents
  selecting them through that option.
- `--length-based` uses the literal string length of symbolic alleles such as
  `<DEL>`, rather than biological length zero. Use the default sequence-based
  merge for deletion alleles.
- Catalog-only records written by merge `--gvcf` currently calculate REFCN
  using the full reference-sequence length instead of motif length; this
  field can therefore be incorrect.

Merge status and completion messages go to stderr. Save them with
`2>merge.log`.
