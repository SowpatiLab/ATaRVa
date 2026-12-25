from sortedcontainers import SortedList
from bisect import bisect_left, bisect_right
from itertools import accumulate

from ATARVA.structures import SNP, SnpMask


NO_SNP_RANGE = 3


def mask_indel_snps(read, read_data):
    """Record the complete indel mask before any SNPs from this read are added.

    Reference coordinates are used for every parsing path. Insertions (and
    the existing B extension) mask p-3 through p+3; a deletion of length L
    masks p-3 through p+L+3, inclusive. Reference skips advance the cursor
    but are not treated as deletions.
    """
    no_snps = read_data.no_snps
    bounds  = []        # start, end (exclusive), start, end, ...; the starts come in order, so ranges are merged as they are added
    last    = 0         # end of the range being extended
    rpos    = read.ref_start
    for operation, length in read.cigartuples:
        if operation == 0 or operation == 7 or operation == 8 or operation == 3:
            rpos += length
            continue
        if operation == 2:
            start = rpos - NO_SNP_RANGE
            rpos += length
        elif operation == 1 or operation == 9:
            start = rpos - NO_SNP_RANGE
        else:
            continue
        end = rpos + NO_SNP_RANGE + 1
        if bounds and start <= last:
            bounds[-1] = last = end
        else:
            bounds += (start if start > 0 else 0, end)
            last = end

    if no_snps:         # exclusions recorded before: merge both sets
        ranges = sorted([*(no_snps.intervals if isinstance(no_snps, SnpMask) else ((p, p) for p in no_snps)),
                         *((s, e - 1) for s, e in zip(bounds[::2], bounds[1::2]))])
        bounds = []
        for first, final in ranges:
            if bounds and first <= bounds[-1]: bounds[-1] = max(bounds[-1], final + 1)
            else: bounds += (first, final + 1)
    read_data.no_snps = SnpMask(tuple(bounds))
    return read_data.no_snps


def make_checker(ranges):
    """Build a function that tells whether a position falls in any (start, end) range."""
    merged = []
    for s, e in sorted(set(ranges)):
        if merged and s <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))
    starts = [s for s, _ in merged]
    ends = [e for _, e in merged]

    def in_ranges(pos):
        i = bisect_right(starts, pos) - 1
        return i >= 0 and pos <= ends[i]

    return in_ranges


def update_multiple_snps(cooper_snp_data, cooper_sorted_snps, cooper_read_data, cooper_prev_reads,
                         snp_qual_cutoff, is_haploid, read, snp_positions, insertion_point,
                         from_md=True):
    """
    Record the substitutions of one read in cooper_snp_data and in the read's data.

    SNPs next to an indel are skipped, and so are SNPs inside any catalogue locus the read overlaps (read.loci), not just
    the loci open in this worker: otherwise the result depends on chunk boundaries and on parsing order.

    :param snp_positions:      (reference position, read position) of each substitution, in reference order
    :param insertion_point:    dictionary of insertion positions and lengths for this read; only used with from_md
    :param from_md:            positions come from an MD tag: relative to the read start and not adjusted for insertions
    """
    if is_haploid: return

    index     = read.index
    rd        = cooper_read_data[index]
    masked    = rd.no_snps.bounds
    read_snps = rd.snps
    quals     = read.query_qualities        # pysam builds a new array on every access: hoist
    seq       = read.query_sequence
    ref_start = read.ref_start

    # --- insertion offsets: prefix sums so each SNP is one bisect, not a dict scan ---
    use_ins = from_md and bool(insertion_point)
    if use_ins:
        ins_keys = sorted(insertion_point)
        ins_cum  = [0]
        ins_cum.extend(accumulate(insertion_point[k] for k in ins_keys))

    # --- merged locus ranges, built once per call ---
    m_starts, m_ends = [], []
    for s, e in read.loci:
        if m_starts and s <= m_ends[-1]:
            if e > m_ends[-1]:
                m_ends[-1] = e
        else:
            m_starts.append(s); m_ends.append(e)

    for pos, qpos in snp_positions:
        if from_md:
            rpos = ref_start + pos
            if use_ins:
                qpos += ins_cum[bisect_left(ins_keys, rpos)]   # sum of insertions with ins < rpos
        else:
            rpos = pos

        if bisect_right(masked, rpos) & 1: continue             # next to an indel

        if m_starts:
            j = bisect_right(m_starts, rpos) - 1
            if j >= 0 and rpos <= m_ends[j]:
                continue

        sub_qval = quals[qpos]
        if sub_qval < snp_qual_cutoff:
            rd.lowq_snps.add(rpos)                              # low-quality ALT: unknown, not REF
            continue

        sub_char = seq[qpos]
        read_snps.add(rpos)

        # drop prev reads that cover this position but lack the SNP (no copy, one bulk removal)
        if cooper_prev_reads:
            stale = []
            for ri in cooper_prev_reads:
                r = cooper_read_data[ri]
                if r.start <= rpos <= r.end and rpos not in r.snps:
                    stale.append(ri)
            if stale:
                cooper_prev_reads.difference_update(stale)

        s = cooper_snp_data.get(rpos)
        if s is None:
            cooper_snp_data[rpos] = SNP(cov=1, sub={sub_char: {index}}, qual={index: sub_qval})
            cooper_sorted_snps.add(rpos)
        else:
            s.cov += 1
            s.qual[index] = sub_qval
            if sub_char not in s.sub:
                s.sub[sub_char] = {index}
            else:
                s.sub[sub_char].add(index)


def parse_mdtag(cooper_snp_data, cooper_sorted_snps, cooper_loci_keys, cooper_loci_info, cooper_read_data, cooper_prev_reads,
                snp_qual_cutoff, is_haploid, read, qpos, insertion_point):
    """
    parse the MD tag of a read to identify SNP positions and update cooper.cooper_snp_data and read.snps accordingly
    :param cooper:             cooper object
    :param read:               read object
    :param qpos:               current position on read sequence (0-based)
    :param insertion_point:    dictionary of insertion positions and lengths for this read
    :return:                   None; updates cooper.cooper_snp_data and read.snps in place
    """

    if cooper_sorted_snps == None:
        cooper_sorted_snps = SortedList()

    base = 0
    sub_base = '0'
    sub_char = ''
    pos = 0

    deletion  = False
    replacing = False

    snp_positions = []

    for i in read.md_tag:

        if deletion:
            if i.isalpha():
                base += 1
                continue
            else: deletion = False

        if i.isnumeric():
            sub_base += i
            if sub_char != '':
                snp_positions.append((pos, qpos))
                replacing = False
                qpos+=1
                sub_char = ''

        elif i.isalpha():
            replacing = True

            if sub_char == '':
                base += int(sub_base)+1
                pos = base - 1
                qpos+=int(sub_base)
            else:
                base += 1
                snp_positions.append((pos, qpos))
                pos = base - 1
                qpos+=1
                sub_char = ''

            sub_base = ''
            sub_char += i

        else: #i == '^':
            deletion = True

            if replacing:
                if sub_char != '':
                    snp_positions.append((pos, qpos))
                    replacing = False
                    qpos+=1
                    sub_char = ''
            else:
                base += int(sub_base)
                qpos+=int(sub_base)
                sub_base = ''


    if sub_char != '':
        snp_positions.append((pos, qpos))

    update_multiple_snps(cooper_snp_data, cooper_sorted_snps, cooper_read_data, cooper_prev_reads,
                         snp_qual_cutoff, is_haploid, read, snp_positions, insertion_point)
