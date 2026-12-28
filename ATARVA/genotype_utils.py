from ATARVA.snp_utils           import haplocluster_reads
from ATARVA.vcf_writer          import write_heterozygous_call
from ATARVA.length_utils        import length_genotyper, length_genotyper_kde, length_genotyper_hdbscan, length_genotyper_model
from ATARVA.length_utils        import write_reads_report
from ATARVA.length_model        import phased_alleles
from ATARVA.decompose           import motif_decomposition, longest_pure_repeat
from ATARVA.sub_operation_utils import alt_sequence, calculate_methylation, length_range

# NOTE: after genotyping and haplogrouping, before reporting the locus build the ALT sequence
#       and calculate methylation level for the haplotypes

# LocusData fields written by haplocluster_reads (saved and restored by the adaptive-window guard)
PHASING_FIELDS = ('is_genotyped', 'skip_code', 'hap_read_sets', 'hap_alen_sets',
                  'phase_mode', 'hap_category', 'n_phasing_snps', 'phasing_snp_quals')


def phase_with_snps(cooper, locus_key):
    """
    SNP phasing with an adaptive window: try --snp-dist; if the locus is not phased and --snp-dist-max is larger,
    retry with --snp-dist-max. A retry that splits a homopolymer into two alleles 1 bp apart is undone (such
    splits are mostly sequencing noise on SNP-phased reads), so the locus goes to the length genotyper.

    :param cooper:    Cooper object
    :param locus_key: locus identifier string
    :return:          minimum SNP position used for phasing, or -1
    """
    locus_data = cooper.cooper_loci_data[locus_key]
    first      = cooper.args.snp_dist
    wide       = max(first, cooper.args.snp_dist_max)

    min_snp = haplocluster_reads(cooper, locus_key, first)
    if locus_data.is_genotyped or wide == first:
        return min_snp

    saved   = {f: getattr(locus_data, f) for f in PHASING_FIELDS}
    min_snp = haplocluster_reads(cooper, locus_key, wide)
    if locus_data.is_genotyped and cooper.cooper_loci_info[locus_key].motif_length == 1:
        lengths = [alt_sequence(locus_data.read_aseqs, sorted(h), cooper.args.amplicon, cooper.poa_aligner)[1]
                   for h in locus_data.hap_read_sets]
        if abs(lengths[0] - lengths[1]) == 1:
            for f, v in saved.items(): setattr(locus_data, f, v)
            return -1
    return min_snp


def sequence_length(allele):
    return 0 if allele == '<DEL>' else len(allele)


def contig_ploidy(contig: str, is_xy: bool) -> int:
    """Treat underscore-suffixed contigs like their parent chromosome."""
    name = contig.partition('_')[0].upper()
    if name in ('Y', 'CHRY'):
        return 1 if is_xy else 0
    if name in ('X', 'CHRX') and is_xy:
        return 1
    return 2


def analyse_genotype(cooper, locus_key):
    """
    genotype the locus based on the read data

    :param cooper: Cooper object
    :param locus_key: locus identifier string
    """

    locus      = cooper.cooper_loci_info[locus_key]
    locus_data = cooper.cooper_loci_data[locus_key]
    logger = cooper.logger

    if logger is not None and cooper.args.haplotag:
        logger.debug('Read haplotags did not resolve two groups in a shared phase set.', extra={'section': 'Genotyping'})

    if cooper.haploid:
        if logger is not None:
            logger.debug('Method K-means length clustering for a haploid locus', extra={'section': 'Genotyping'})
        length_genotyper(cooper, locus_key)
        return

    min_snp  = phase_with_snps(cooper, locus_key)
    hp_rates = getattr(cooper.args, 'hp_rates', None) if locus.motif_length == 1 else None

    if not locus_data.is_genotyped: # if the loci has no significant snps
        if logger is not None:
            reason = 'Too few informative SNPs' if min_snp == -1 else 'Insufficient read support for SNP phasing'
            logger.debug('%s. Falling back to length clustering.', reason, extra={'section': 'Genotyping'})
        if hp_rates is not None:
            if logger is not None:
                logger.debug('Method homopolymer length model', extra={'section': 'Genotyping'})
            length_genotyper_model(cooper, locus_key, hp_rates)
            return
        if cooper.args.amplicon:
            if logger is not None:
                logger.debug('Method KDE length clustering', extra={'section': 'Genotyping'})
            length_genotyper_kde(cooper, locus_key)
        if not locus_data.is_genotyped: # if the loci has significant snps but not enough to haplotype
            if logger is not None:
                if cooper.args.amplicon:
                    logger.debug('KDE clustering did not resolve a call.', extra={'section': 'Genotyping'})
                logger.debug('Method HDBSCAN length and edit-distance clustering', extra={'section': 'Genotyping'})
            length_genotyper_hdbscan(cooper, locus_key)
        return

    if logger is not None:
        logger.debug('Method SNP phasing using %d SNPs', locus_data.n_phasing_snps, extra={'section': 'Genotyping'})
    if min_snp != -1:
        snp_left_boundary = locus.start - max(cooper.args.snp_dist, cooper.args.snp_dist_max)
        min_idx = 0
        for each_spos in cooper.cooper_sorted_snps:
            if each_spos >= snp_left_boundary:
                break
            del cooper.cooper_snp_data[each_spos]
            min_idx += 1
        del cooper.cooper_sorted_snps[:min_idx]

    phased_reads = set().union(*locus_data.hap_read_sets)
    alleles = tuple(
        alt_sequence(
            locus_data.read_aseqs, sorted(hap_reads), cooper.args.amplicon, cooper.poa_aligner,
            locus_key=locus_key, logger=logger, read_names=locus_data.read_names, allele_group=f'H{i + 1}',
        )[0]
        for i, hap_reads in enumerate(locus_data.hap_read_sets)
    )
    if hp_rates is not None:
        ungrouped = [locus_data.read_alens[rid][0] for rid in locus_data.reads if rid not in phased_reads]
        consensus = alleles
        alleles   = phased_alleles(locus.motif.upper(), consensus, (*locus_data.hap_alen_sets, ungrouped), hp_rates)
        if logger is not None and alleles != consensus:
            logger.debug('Homopolymer length model changed the alleles from %s to %s bp',
                         *(','.join(str(sequence_length(a)) for a in pair) for pair in (consensus, alleles)),
                         extra={'section': 'Genotyping'})

    for i, hap_reads in enumerate(locus_data.hap_read_sets):
        hap_reads   = sorted(hap_reads)
        hap_lengths = locus_data.hap_alen_sets[i]
        ALT, allele_length = alleles[i], sequence_length(alleles[i])
        lower, upper = length_range(hap_lengths)
        ucluster = [str(a) for a in sorted([x for x in hap_lengths if x < lower or x > upper])]
        if i == 0:
            locus_data.gt_aseqs        = (ALT, locus_data.gt_aseqs[1])
            locus_data.gt_alens        = (allele_length, locus_data.gt_alens[1])
            locus_data.hap_meth_data   = (calculate_methylation(cooper, hap_reads, locus_data.read_methylation, ALT), locus_data.hap_meth_data[1])
            locus_data.gt_arange       = (f'{lower}-{upper}', locus_data.gt_arange[1])
            locus_data.gt_ucluster     = ('-'.join(ucluster), locus_data.gt_ucluster[1])
            if cooper.args.decompose and ALT != '<DEL>':
                decomp_seq, nonrep_fraction = motif_decomposition(ALT, locus.motif_length)
                lpm, lpcn  = longest_pure_repeat(decomp_seq, locus.motif)
                locus_data.gt_lpm          = (lpm,  locus_data.gt_lpm[1])
                locus_data.gt_lpcn         = (lpcn, locus_data.gt_lpcn[1])
                locus_data.gt_decomp_seqs  = (decomp_seq, locus_data.gt_decomp_seqs[1])
        else:
            locus_data.gt_aseqs        = (locus_data.gt_aseqs[0], ALT)
            locus_data.gt_alens        = (locus_data.gt_alens[0], allele_length)
            locus_data.hap_meth_data   = (locus_data.hap_meth_data[0], calculate_methylation(cooper, hap_reads, locus_data.read_methylation, ALT))
            locus_data.gt_arange       = (locus_data.gt_arange[0], f'{lower}-{upper}')
            locus_data.gt_ucluster     = (locus_data.gt_ucluster[0], '-'.join(ucluster))
            if cooper.args.decompose and ALT != '<DEL>':
                decomp_seq, nonrep_fraction = motif_decomposition(ALT, locus.motif_length)
                lpm, lpcn  = longest_pure_repeat(decomp_seq, locus.motif)
                locus_data.gt_lpm          = (locus_data.gt_lpm[0],  lpm)
                locus_data.gt_lpcn         = (locus_data.gt_lpcn[0], lpcn)
                locus_data.gt_decomp_seqs  = (locus_data.gt_decomp_seqs[0], decomp_seq)

        if cooper.args.detailed:
            write_reads_report(cooper, locus_key, locus_data, hap_reads, f'H{i+1}') # hap_label is 'H1' or 'H2' for heterozygous loci

    ucluster = [len(locus_data.read_aseqs[rid][0]) for rid in locus_data.reads if rid not in phased_reads]
    if ucluster:
        locus_data.gt_ucluster = (locus_data.gt_ucluster[0], locus_data.gt_ucluster[1], '-'.join([str(x) for x in sorted(ucluster)]))

    if cooper.args.detailed:
        ucluster_reads = [rid for rid in locus_data.reads if rid not in phased_reads]
        write_reads_report(cooper, locus_key, locus_data, ucluster_reads, 'OL') # hap_label is 'OL' for outlier alleles

    write_heterozygous_call(cooper, locus_key)

    return
