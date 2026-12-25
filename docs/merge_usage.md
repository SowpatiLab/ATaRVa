# Tamatr - Tool for Aggregating & Merging ATaRVa TR VCFs

<p align=center>
  <img src="../lib/Tamatr_logo.png" alt="Tamatr logo" width="200"/>
</p>

`atarva merge` combines single-sample ATaRVa VCFs from the same repeat catalog
into a BGZF-compressed cohort VCF. It uses pysam for indexed access and NumPy
for consensus calculations. `--threads` controls worker processes.

## Input requirements

- `-i` / `--vcfs` requires one or more bgzipped, tabix-indexed VCF paths, with
  one sample per VCF and distinct sample names. Pass the VCF paths directly.
  FORMAT layouts may differ between records.
- `-r` / `--regions` is the sorted, bgzipped, tabix-indexed repeat catalog.
- `-f` / `--fasta` is the matching indexed reference FASTA.
- `-o` / `--out` requires an output path in an existing directory.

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
                        contigs to merge, e.g. chr1 chr12 [default: contigs
                        present in input VCF indexes]
  --format-keys <STR> [<STR> ...]
                        FORMAT keys to keep in output. GT is by default part
                        of the output. (default:
                        GT,AL,CN,LPM,LPS,AR,SD,DP,SN,SQ,MA,MR,DS,MV,OL,FV,PS).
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

Output is BGZF-compressed and tabix-indexed. For example, `-o cohort.vcf`
creates `cohort.vcf.gz` and `cohort.vcf.gz.tbi`.

Without `--contigs`, contigs come from the input VCF indexes. `--gvcf` adds
records with `FILTER=FAIL` for catalog loci absent from all inputs on those
selected contigs. A sample without a record at a merged locus receives
`GT=./.` and `.` for the other selected FORMAT fields. Records with at least
one input record use `FILTER=PASS`, regardless of the input FILTER values.

By default, alternate alleles are merged by sequence. `--length-based`
groups alleles by length, maps alleles of reference length to genotype
index `0`, and produces one consensus sequence for each non-reference length.
Both modes remap GT and recompute INFO `AN` and `AC` from the merged genotypes.

## Examples

### Basic merge

```bash
atarva merge -i file1.vcf.gz file2.vcf.gz -r regions.bed.gz -f ref.fa -o cohort.vcf.gz
```

### Multiple workers and missing catalog loci

```bash
atarva merge -i file1.vcf.gz file2.vcf.gz -r regions.bed.gz -f ref.fa -o cohort.vcf.gz -t 4 --gvcf
```

## List options and missing loci

`--contigs chr1 chr2` selects contigs. `--format-keys GT DP` selects output
fields; GT is always included first. Both options also accept comma-separated
values, such as `--contigs chr1,chr2 --format-keys GT,DP`.

The output takes FORMAT definitions from the first input VCF's header. To
keep debug histograms, put a debug-enabled VCF first and explicitly include
`RAL` and `RAF` in `--format-keys` along with the other fields you want.

Contigs missing from every input VCF index are not processed by default,
including with `--gvcf`. Select them explicitly with `--contigs` to include
catalog-only loci on those contigs. Merge reports an error if a selected contig is missing from the catalog's tabix index.

Length-based merging preserves `<DEL>` as a zero-length deletion allele.
Catalog-only gVCF records calculate REFCN as interval length divided by motif
length, rounded down.

Merge status and completion messages go to stderr. Save them with
`2>merge.log`.
