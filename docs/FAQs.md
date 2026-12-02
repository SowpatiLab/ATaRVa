# Frequently asked questions

## Which genotyping mode should I use?

ATaRVa streams reads in coordinate order and processes the loci spanned by
each read. Large catalog gaps are excluded from read-fetch ranges. There
are no current `--read-wise`, `--locus-wise`, or `--loci-wise` switches.
Locus-wise mode was removed in v0.9.5.

Default diploid genotyping uses suitable HP/PS groups when `--haplotag HP`
is supplied, then SNP phasing and HDBSCAN fallback as needed. XY karyotypes
use the haploid length-genotyping path on X/Y loci.

`--amplicon` is for amplified targeted data. It tries KDE before HDBSCAN
when SNP-based phasing fails, enables softclip processing, raises the default
read limit to 5000, and keeps the flank default at 10 bp. The parser's
cluster-fraction default remains 0.2; KDE also has its own internal cutoffs.

## How do I request per-read information?

Use `--detailed`. It writes `<output_stem>_reads.tsv` with per-read repeat
sequence, length, motif decomposition, available methylation scores,
assigned `H1`/`H2`/`OL` label, and alignment STRAND. It does not require
`--decompose` to populate its per-read DS column. See the
[report column definitions](genotype_usage.md#--detailed).

## Where are outputs and debug logs written?

By default, each alignment produces `<alignment_stem>.vcf` in the working
directory. Use `-o sample.vcf` for one alignment. For multiple alignments,
create the output directory first and use `-o results/`; automatic directory
creation is not present in this checkout. `-o results.vcf` with multiple
inputs likewise uses the existing `results/` directory.

`--debug-mode` / `-log` writes `<output_stem>_debug.log`. Worker fragments are
merged into one log per sample. The file can be empty if no locus has enough
supporting reads. A new run replaces earlier debug entries.

Console output is separate: progress and errors use stderr, while tag
detection messages use stdout. Use `>run.log 2>&1` to capture both. The
current `CPU time` label is elapsed wall-clock time.

## What happens when the BAM is empty?

An empty indexed BAM with a valid coordinate-sorted header produces a
header-only VCF by default. With `--gvcf`, catalog loci on selected contigs
receive missing genotype values, `DP=0`, and `FILTER=FAIL`. Missing calls do
not mean homozygous reference genotypes.

## Current code limitations

- Multi-base CIGAR `X` runs currently contribute only their first mismatch to
  SNP collection. Extended-CIGAR input can therefore lose phasing information.

- Convert SAM to sorted, indexed BAM first. The parser accepts the SAM format
  name, but regional fetching fails for SAM.
- Create output directories before invoking genotype. Parent directories are
  not created automatically.
- Merge's explicit `--contigs` and `--format-keys` options currently fail;
  use defaults. See the [merge limitations](merge_usage.md#current-implementation-limitations)
  for contig coverage, symbolic deletion, and catalog-only REFCN limitations.
- The Dockerfile still targets Python 3.9 and an old source layout; use the
  Python installation instructions in the [README](../README.md).
