## Changelog

### Unreleased

#### Genotyping and input validation

* Added a homopolymer length model (`--hp-model`, on by default). It learns the sample's own read length errors before genotyping and uses them to set the allele lengths of diploid homopolymers, with or without SNP phasing. Homopolymer calls therefore differ from v0.10.0; `--hp-model off` restores the previous calls. `--hp-model-loci` sets how many homopolymers it learns from.
* Made SNP-based haplotype ordering independent of Python's hash seed by processing alternate bases in a fixed order.
* Skipped chromosome Y for XX samples, including when `--contigs` selects Y and when `--gvcf` is enabled. The filter applies per sample in mixed XX/XY runs and recognizes `Y`, `chrY`, and their underscore-suffixed contigs regardless of case.
* Added tabix validation to `genotype` and `merge`. Both commands report which selected contigs are missing from the repeat catalog's index.

#### Memory and alignment

* Replaced the abPOA sequence-length cutoff with a per-allele memory estimate. By default, each allele has an 8 GiB POA budget. Workers share a lock for default-mode POA estimates of at least 1 GiB and use temporary aligners for estimates of at least 8 million cells.
* Added `genotype --mem` to set a shared memory budget in decimal GB. ATaRVa assumes 480 MB per worker for buffered reads, loci, SNPs, and other worker data. It subtracts those allowances from `--mem` to get the sample-wide POA budget, with a minimum of zero, then divides that budget equally among workers. For example, `--mem 16 -t 8` with eight workers leaves 12.16 GB for POA, or 1.52 GB per worker. POAs that fit within one worker's share can run concurrently. Larger POAs that fit the sample-wide budget take the alignment lock and wait for active POAs to finish. These fixed thresholds make consensus selection independent of worker timing. See the [`--mem` usage guide](genotype_usage.md#--mem).
* When full POA exceeds the applicable budget, ATaRVa selects reads closest to the median length after outlier filtering, adding each read that fits. With `--mem`, this selection uses the sample-wide budget after acquiring the alignment lock. If fewer than two reads fit, ATaRVa builds a majority consensus from reads of the selected median length.
* Fixed a native SSW query-profile memory leak and added a Parasail fallback when traceback buffer sizing or alignment scores could exceed SSW's integer limits.
* Raised the estimated SSW traceback threshold for acquiring the shared alignment lock to 1 GiB.
* Limited the genotyping and read-retention window to the aligned reference span when either terminal soft clip is 30 kb or longer. Debug logging streams potentially affected loci separately.
* Reduced supplementary-alignment cache memory by retaining alignment coordinates and CIGAR, keeping an original BAM record only when it can supply the full query for stitching, and parsing modified bases when needed.
* Stored indel-related SNP exclusions as merged intervals so memory scales with the number of intervals, even for long deletions.
* Switched flank insertion fit checks to Parasail. Insertions over 30 kb are assigned to the first candidate repeat in catalog order without alignment, and the assignment is recorded in the debug log.

#### Output and diagnostics

* Compressed the `--detailed` per-read report by default as `_reads.tsv.gz`.
* Wrote one gzip-compressed `_debug.log.gz` per sample. Grouped read support, flank rescue, genotyping decisions, and call outcomes by locus, including skipped loci without VCF records. Added a separate soft-clip section with read names and candidate loci, plus a sample summary with counts by skip reason and rescue method.
* Logged consensus outliers by read name and allele length. When full abPOA is skipped, the locus log reports the allele group, the estimated memory for aligning all retained reads, the available POA budget in decimal GB, and whether subset POA or median-length consensus was used.
* Logged each compared flank insertion candidate, including alignment identity, the percentage of the insertion matched, the alignment score, and the highest-scoring locus that passed the fit filters.
* Added a [debug log guide](debug_log.md) that explains the output and how to interpret its counters.

### v0.10.0

#### Genotyping and phasing

* Fixed `--haplotag` phasing for reads with a shared phase set and corrected phase-set tracking when reads are evicted at the depth cap.
* Corrected SNP detection for consecutive mismatches in extended CIGAR operations such as `3X`. Reads use their available alignment annotations individually.
* Applied a shared 3-base indel exclusion mask to CIGAR, MD, and CS SNP detection, including reference-support counting. SNPs inside catalog repeats are excluded from phasing even near worker boundaries.
* Fixed worker splitting for nested and overlapping loci and contigs with a single locus. Clamped flanking-region fetches at contig starts.
* Bypassed the high-coverage window read-skipping heuristic in amplicon mode.
* Sped up per-read processing, SNP window selection, and consensus outlier filtering. Corrected median-length selection for long consensus sequences.

#### VCF and diagnostics

* Added debug-only `RAL` and `RAF` FORMAT fields for distinct read allele lengths and corresponding read counts, in H1, H2, and unassigned order.
* Added `--detailed` to write a `_reads.tsv` report with read IDs, haplogroup assignments, allele lengths and sequences, motif decomposition, methylation, and strand.
* Corrected VCF FORMAT types and cardinalities for haploid and diploid calls, use of `.` for missing values, and `PS` encoding as an integer. `SN` counts selected phasing SNPs and `SQ` reports one maximum ALT base quality per selected SNP.
* Omitted `AC` from records with no ALT allele and clarified the `END`, `REFCN`, and `FV` field descriptions.
* Fixed debug log naming and worker-log concatenation. Each run replaces the previous debug log for the same output.
* Handled empty indexed BAMs with a zero read-length estimate. These inputs produce header-only VCFs by default and uncovered catalog records with `--gvcf`.

#### Merge

* Fixed worker boundaries that could drop final or overlapping loci, and fixed FORMAT selection when input records use different column orders.
* Recomputed `AN` and `AC` from the called genotypes in both sequence-based and length-based merges.
* Preserved symbolic deletions in length-based merge and corrected reference copy numbers for catalog-only gVCF records.
* Accepted space- and comma-separated merge list options and kept `GT` first in FORMAT.

#### CLI, installation, and documentation

* Created missing output directories for multi-sample genotyping and directory-style output paths. Rejected duplicate input sample stems before they could overwrite results.
* Reported locus-based progress across workers, fixed duplicate progress increments, and improved worker-failure and invalid-input reporting.
* Updated the Docker build to use Python 3.12, install the local checkout and native SSW library, and run build-time smoke checks. Added GNU autotools for ARM64 Parasail source builds and verified native Parasail alignment during the build.
* Aligned installation metadata with Python 3.10–3.12 and pinned StringZilla to 3.12.6 in the Conda environment.
* Built a universal macOS wheel with a Smith–Waterman library targeting macOS 10.13 on Intel and 11.0 on Apple Silicon.
* Updated CLI help and usage guides for flags, amplicon defaults, VCF fields, and output paths. Documented SAM regional-fetch limitations and Docker prerequisites, data mounts, and index files. Corrected README links, image names, and command examples.

Historical entries below describe behavior at the time of each release;
use the current usage guides for the available flags and defaults.

### v0.9.5
* Fixed missing entries bug in merged VCF file. Added length-based merging option in VCF merging.
* Added the LPM and LPS tags in format field of the output VCF file to match with v0.7.1. LPM - Longest Pure Motif, LPS - Longest Pure Copy Number.
* Removed locus mode. Splitting the catalog to exclude large regions without repeats consequently skipping reads in those regions.
* Added a `--gvcf` option to output a gVCF file with all repeat loci as in the input catalog.
* Filtering out outliers using HDBSCAN in non-amplicon mode before generating the consensus sequence.
* Fixed output for the `--methviz` tag.

### v0.9.4
* Fixed read contribution thresholds for each haplogroup to match with ATaRVA v0.7.1.
* Introduce `ref_snps` in read_data structure and optimized `record_ref_snps` function to reduce the time taken.
* Clearing out supplementary alignments data as the reads are deleted.
* Optimized Q value phasing using numpy array operations to reduce the time taken.
* Threshold for sequence lengths considered for abPOA consensus sequence generation. Limit of 10kb on median length and 5kb difference between the longest and median sequences.

### v0.9.3
* New VCF merging strategy implemented
* Removed the `--rna` and `--instability` options.

### v0.9.2
* Changed `--phasing-read` to `--phased-frac` to specify the minimum fraction of phased reads required for haplotyping. The default value is set to 0.6.
* Changed `--snp-read` to `--cluster-frac` to specify the minimum fraction of reads required for clustering. The default value is set to 0.2.
* Removed processing of softclipped and supplementary alignments by default. Users can enable this feature using the `--use-softclip` option.
* Included the processing of supplementary alignments along with softclipped portions of the reads.
* Reintroduced `--locus-wise` and `--amplicon` options for genotyping mode selection.
* Debugged the merge functionality.

### v0.9.1
* Includes a `--strict` mode to ignore the variants in the flank and flag a locus with flanking variations using FV.
* Included an option to skip using softclipped portions of the reads for genotyping using `--skip-softclip` option.
* Include phase set number for haplotagged BAMs

### v0.7.1+ext0.01
* Reports PS (phase set) in the VCF for haplotagged BAM inputs.
* Fixed - Report SQ value as '.' for loci with no informative SNPs.

### v0.7.1+ext
* First release. Extended version of ATaRVa with additional features as below.
* Default processing of the softclipped portions of the read to search for the presence of repeat loci from the catalogs by searching for the flanking sequences.
* Implements a slightly different version of read-haplogrouping based on the informative SNPs. The reads are hierarchically grouped based on the minimising the Qvalue penalty of the informative SNPs.
* Added a new option `--rna` to enable genotyping of tandem repeats from RNA-seq data. This option is designed to parse the CIGAR string of the typically RNA-seq alignment which include introns and other splicing events encoded as N.
* Added a new option `--instability` which outputs an additional file with allele information from each read at a locus
* Changed `--format` to `--aln-format` to specify the input format for alignment file.

### v0.7.1
* Fixed NumPy version dependency issues across Python versions
* Updated the KDE clustering score calculation formula by incorporating a skewness-based parameter

### v0.7.0
* Replaced K-means clustering in `--amplicon` mode and non-SNP regions with KDE-based clustering and edit-distance–based HDBSCAN.
* Forced all loci into `haplotyping` mode to ensure clustering is performed, even when most reads support a single allele.
* Added `LPM` tag in the VCF_SAMPLE column to report longest pure repeat motif and its copy number.
* Updated ALT allele assignment to prioritize sequence comparison against the reference sequence instead of relying solely on allele length.
* Improved consensus sequence generation by modifying sequence ordering:
  * WGS mode now orders sequences based on the mode of allele lengths.
  * `--amplicon` mode orders sequences alternately from both sides of the median allele length.

### v0.6.0
* Fixed an incorrect code modification that caused `--amplicon` mode to produce incorrect results in previous version(V0.5.0)
* Fixed bugs in `loci-wise` mode related to storing SNP info
* Introduced subcommands to separate operating modes [`genotype` & `merge`]
* Added `MV` tag in the VCF_SAMPLE column to report base-wise methylation level for visualization purpose
* Changed the name of `MM` tag into `MA`
* Improvised the mean methylation level calculation in `MA` tag
* Increased the default `--snp-qual` from 13 to 20
* Added `CN` and `REFCN` tags to the VCF to report motif copy number in the sample and INFO fields, respectively.

### v0.5.0
* Changed the VCF-START column into 1-based coordinate system
* Included `START` tag in VCF-INFO column with 0-based coordinate system
* Added `MR` tags in the VCF_SAMPLE column to report the supporting read count for mean methylation level
* Added a confirmation step to check `MM` extraction from the reverse strand
* Added a `loci-wise` flag to perform region-wise genotyping (instead of the default read-wise mode) for BED files with sparse regions
* Improved Motif-decomposition script to maintain consistent representation of a motif (cyclic variation check)

### v0.4.0
* Added `MM` tag in VCF_SAMPLE column for mean methylation level
* Modified `AR` tag in VCF-SAMPLE column with central 95% allele range
* Implemented DBSCAN clustering in `amplicon` mode to check for multiple clusters
* Fixed bugs in decomposition function [#8](https://github.com/SowpatiLab/ATaRVa/issues/8)

### v0.3.1
* Added checkpoint in amplicon mode for non-repeatedness in ALT sequence
* Refined Motif-decomposition sequence for motif breaks
* Added `AR` tag in VCF-SAMPLE column for allele range

### v0.3.0
* Added `--amplicon` mode for targeted sequencing data
* Added function to convert eqx read sequence
* Improved Outlier cleaning in K-Means clustering
* Implemented De-novo motif identification in motif-decomposition
* Added optional tag `ID` in INFO field if BED input has additional column

### v0.2.0
* Added `--haplotag` argument to enable the use of haplotag information for genotyping.
* Fixed bugs in SNP-based clustering.
* Replaced the use of the mode function with a consensus-based approach for final allele derivation.
* Removed `PC` tag from the FORMAT field of the output VCF.

### v0.1.2
* Modified input arguments.

### v0.1.1
* Added a Mac OS compatible <code>.so</code> file.

### v0.1
* First release.
