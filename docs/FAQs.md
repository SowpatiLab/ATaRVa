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

Use `--detailed`. It writes `<output_stem>_reads.tsv.gz` with per-read repeat
sequence, length, motif decomposition, available methylation scores,
assigned `H1`/`H2`/`OL` label, and alignment STRAND. It does not require
`--decompose` to populate its per-read DS column. See the
[report column definitions](genotype_usage.md#--detailed).

## Where are outputs and debug logs written?

By default, each alignment produces `<alignment_stem>.vcf` in the working
directory. Use `-o sample.vcf` for one alignment. For multiple alignments,
use `-o results/` to select an output directory; missing directories are
created automatically. `-o results.vcf` uses `results/` for multiple inputs.
Input filename stems must be unique; duplicate sample names are rejected
before writing outputs to prevent overwrites.

`--debug-mode` / `-log` writes `<output_stem>_debug.log.gz`. Worker fragments are
merged into one gzip-compressed log per sample. A new run replaces earlier debug entries.
See the [debug log guide](debug_log.md) for field definitions.

Console output is separate: progress and errors use stderr, while tag
detection messages use stdout. Use `>run.log 2>&1` to capture both. The
`Elapsed time` label reports wall-clock time.

## What happens when the BAM is empty?

An empty indexed BAM with a valid coordinate-sorted header produces a
header-only VCF by default. With `--gvcf`, catalog loci on selected contigs
receive missing genotype values, `DP=0`, and `FILTER=FAIL`. Missing calls do
not mean homozygous reference genotypes.

## Current code limitations

- Convert SAM to sorted, indexed BAM first. The parser accepts the SAM format
  name, but regional fetching fails for SAM.
- Merge defaults to contigs in the input VCF indexes. Use `--contigs` to select
  catalog-only contigs explicitly when using `--gvcf`; see the
  [merge guide](merge_usage.md#list-options-and-missing-loci).

## How do I run ATaRVa in Docker?

Start Docker's engine and check `docker info`, then build from the repository
root with `docker build -t atarva .`. The image uses Python 3.12 and starts the
installed `atarva` command. A recent Buildx installation is required for the
optional `docker buildx build --check .` configuration check.

Mount your data directory at `/data` so the container can read inputs and
write outputs. If the reference is elsewhere, mount that directory too,
for example at `/references` with `:ro`. Use `/data/...` and `/references/...`
in the ATaRVa arguments. Host paths are accessible only through a mount.
Keep input indexes in the corresponding mounted directories. See the
[build, smoke-test, and data-mount examples](../README.md#docker-installation).
