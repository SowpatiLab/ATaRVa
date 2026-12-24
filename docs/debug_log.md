# ATaRVa debug log

Run `atarva genotype` with `--debug-mode` or `-log` to write `<output_stem>_debug.log.gz`. ATaRVa combines worker output into one gzip-compressed text log per sample. In multi-sample runs, each log sits beside its sample's VCF. A rerun with the same output stem replaces the log.

```sh
atarva genotype -f ref.fa -b sample.bam -r regions.bed.gz -o sample.vcf --debug-mode
gzip -dc sample_debug.log.gz | less
```

The debug log records genotyping decisions. To capture progress and command-line errors, redirect console output with `>run.log 2>&1`. For a table of per-read alleles, use `--detailed`, which writes `<output_stem>_reads.tsv.gz`. [Genotyping options](genotype_usage.md)

## Locus blocks

Each block starts with `--- Locus chrom:start-end-motif ---`. The coordinates match the catalog's zero-based start and exclusive end. A block contains the headings relevant to that locus.

| Heading | What it reports |
| --- | --- |
| **Read support** | Aligned overlaps after the mapping, secondary-alignment, and window filters, usable spanning reads, reads bypassed at the depth cap, and reads retained for genotyping. |
| **Flank rescue** | Soft-clip and supplementary-alignment checks and the number of usable spans each method recovered. This section appears when soft-clip processing is enabled through `--use-softclip` or `--amplicon`. |
| **Flank insertions** | The count of flank insertions assigned to the locus and any assignment of an insertion longer than 30,000 bp to the first candidate repeat without alignment. The `Partial` and `Complete` fields currently stay at zero. |
| **Genotyping** | The method used or attempted, such as read haplotags, SNP phasing, or length clustering. The log also gives the reason for a fallback when available. |
| **Consensus** | Per-allele-group outliers and memory-limit fallbacks. Outlier entries list the removed read names and allele lengths in base pairs. |
| **Outcome** | A call with supporting read counts by allele group, or a skipped locus with its reason. The skip entry includes retained depth and `--min-reads` when locus read data are available. |

In this example, 12 usable reads reached genotyping and the locus was skipped because the run required at least 20.

```text
--- Locus chrT:1000-1006-CAG ---
  [Read support]
    Aligned overlaps after mapping and window filters 12 | Usable spans before depth selection 12 | Bypassed at depth cap 0 | Retained for genotyping 12
  [Outcome]
    Skipped locus. Insufficient usable read support (locus depth 12, --min-reads 20).
```

### Read support and rescue

- **Aligned overlaps** counts original alignments that overlap the repeat and reach the locus loop after the initial read filters.
- **Usable spans before depth selection** counts reads that yield usable allele evidence across the repeat and pass the supplementary-alignment duplicate check. It includes reads rescued by soft clips or supplementary alignments.
- **Bypassed at depth cap** counts reads skipped before allele extraction because their candidate loci already had enough higher-quality support.
- **Retained for genotyping** counts reads carried into genotyping after depth selection. The **Outcome** counts describe the final allele groups. Consensus can remove reads within those groups when building their allele sequences.

A **soft-clip rescue** counts a usable span completed by realigning clipped bases. A **supplementary rescue** counts a usable span completed by incorporating a supplementary alignment before soft-clip realignment. If both steps were needed to span the repeat, the read counts as a soft-clip rescue. A check can finish without producing a usable span.

### Flank insertion comparisons

The log reports each candidate locus tested against the insertion. **Aligned identity** divides exact matches by local alignment columns, including gap columns. **Insertion matched** divides those matches by the full insertion length, so a perfect match to only a short stretch can still have a low insertion match percentage. The **maximum-match locus** is the candidate with the highest alignment score among those that pass the fit filters.

### Consensus and memory limits

The log reports whether an allele group used full POA, subset POA, or the median-length fallback. Full and subset entries report the number of reads used after outlier filtering, their length range, and the estimated alignment memory in decimal GB. When full abPOA is skipped, the entry reports the estimated memory needed to align all retained reads and the budget available for comparison.

The default limit is 8 GiB (`8.59 GB`). With `--mem`, the limit for full or subset POA is the sample-wide budget left after subtracting 480 MB per worker. When full POA exceeds the limit, ATaRVa starts with a median-length read and considers all reads that remain after outlier filtering, closest to the median length first. It adds each read that fits and keeps checking later candidates after a read exceeds the budget. If fewer than two reads fit, ATaRVa uses a base-by-base majority consensus from reads of the selected median length. The fallback entry reports the full estimate, the effective limit, and the number and length of reads used.

## Skipped soft-clip processing

This section lists reads for which either terminal soft clip is **30,000 bp or longer** and at least one candidate locus needed flank checking. Each entry gives the read's query name, both clip lengths, the cutoff, and the catalog loci that could be affected. Check the **Outcome** in each affected locus block to see whether ATaRVa called it using the available evidence. The section shows `None.` when it has no entries.

## Sample summary

The summary combines counts across workers for the selected catalog loci.

| Field | What it counts |
| --- | --- |
| **Loci in catalog selection** | Called and skipped loci in the selected catalog. |
| **Attempted** | Loci with read data that entered genotype processing, including loci with insufficient depth or an unresolved call. |
| **Called** | Loci that received a genotype. |
| **Skipped** | Loci without a genotype, including loci where no usable reads reached genotyping. The following lines break down the reasons. |
| **Soft-clip skip entries** | Entries in the skipped soft-clip section. One entry can list several loci. |
| **Loci with usable rescue** | Loci with at least one usable rescued read for the named method. The parenthetical count shows how many of those loci received a call. |

Skip reasons include no usable reads reaching genotyping, insufficient usable read support, insufficient haplogroup support, and an unresolved call. A skipped locus appears in the debug log even when it has no VCF row. [gVCF behavior](genotype_usage.md#--gvcf)
