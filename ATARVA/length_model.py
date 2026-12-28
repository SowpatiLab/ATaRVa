"""
Homopolymer length model: how often reads of one sample get a homopolymer length wrong, and by how much.

The error rates are learned from the sample itself, once, before genotyping:
  1. collect_loci    read lengths over reference homopolymers, in windows spread over the genome
  2. anchored_rates  count (read length - reference length); no genotypes are needed
  3. learn_rates     call every locus with those rates, then count again against the called lengths
Step 3 removes most of the real variants that step 2 counts as errors. score_lengths then compares
"all reads come from one length" with "the reads come from two lengths".
"""
import gzip
import os
import re
import sys
import zlib
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict, namedtuple
from math import exp, log, log1p

import numpy as np
import pysam

# --- learning set ---
MIN_REPEAT       = 7        # shortest reference homopolymer used for learning (bp)
MIN_LOCUS_READS  = 10       # reads needed at a homopolymer
MAX_WINDOW_READS = 100      # reads used per window
READ_FLANK       = 10       # aligned bases needed beyond the repeat on both sides
WINDOW           = 20_000   # window size (bp)
MAX_WINDOWS      = 5_000    # windows tried before giving up
PROBE_WINDOWS    = 500      # windows after which a sparse BAM is recognised
SPARSE_LOCI      = 3_000    # expected yield of MAX_WINDOWS below this: search near the catalog loci
MIN_LOCI         = 100      # fewer usable homopolymers: no model
WARN_LOCI        = 1_000    # fewer usable homopolymers: model, with a warning
SKIP_FLAGS       = 0xD04    # unmapped, secondary, duplicate, supplementary
CRAM_OPTIONS     = [b'required_fields=0x3e', b'decode_md=0']     # flag, contig, position, MAPQ, CIGAR: no bases or qualities

# --- rates ---
MAX_ERROR  = 12             # errors are counted from -12 to +12 bp, plus one bin for anything larger
OTHER      = 2 * MAX_ERROR + 1
N_BINS     = OTHER + 1
STEP       = 3              # lengths are grouped in steps of 3 bp ...
LAST_STEP  = 12             # ... up to 36 bp; longer alleles share the last step
MAX_LENGTH = STEP * LAST_STEP + 1
PRIOR      = 50             # pseudo-reads that pull a step with few reads towards all lengths of its base
MIN_COUNT  = 0.02

# --- scoring ---
MAX_CANDIDATES = 7          # most frequent read lengths considered as alleles
LEARN_GAIN     = 4.0        # score gain needed for two lengths while learning
PHASED_GAIN    = 0.5        # score gain needed for two lengths when SNPs separated the reads
UNPHASED_GAIN  = 6.0        # score gain needed for two lengths otherwise
MIN_ERROR_RUN  = 5          # shorter runs beside the longest one are taken as error-free (bp)
LOG_HALF       = log(0.5)

REPEATS = re.compile(r'(A{%d,}|C{%d,}|G{%d,}|T{%d,})|(([ACGT]{2,6}?)\3{2,}(?=[ACGT]))' % ((MIN_REPEAT,) * 4))
NUMBERED = re.compile(r'(chr)?\d+$')
NOT_DIPLOID = {'X', 'Y', 'W', 'Z', 'M', 'MT'}

LengthScore = namedtuple('LengthScore', 'single pair gain')
LengthScore.__doc__ = """
single: best single length. pair: best two lengths (in group order for phased reads), or None.
gain: log likelihood of the pair minus that of the single length.
"""


def base_class(base):
    return 'AT' if base in ('A', 'T') else 'CG'


class LengthRates:
    """Log probabilities of read length errors for each base class and allele length."""

    def __init__(self, counts):
        """:param counts: {(base class, allele length): [reads per error bin]}"""
        self.reads = {}
        self.combined = {}                                        # tables of InterruptedRates
        self._tables = {}
        for base in ('AT', 'CG'):
            steps = defaultdict(lambda: [0.0] * N_BINS)
            for (b, length), bins in counts.items():
                if b == base:
                    step = steps[min(length // STEP, LAST_STEP)]
                    for i, n in enumerate(bins): step[i] += n
            self.reads[base] = {s: sum(bins) for s, bins in sorted(steps.items())}
            if steps:
                self._tables[base] = self._smooth(steps)
        for base, other in (('AT', 'CG'), ('CG', 'AT')):          # no training data for this base class
            if base not in self._tables and other in self._tables:
                self._tables[base] = self._tables[other]

    @staticmethod
    def _smooth(steps):
        """Tables for each length: a straight-line mix of the two nearest steps (centres at 1, 4, 7, 10 ... bp)."""
        pooled = [sum(col) for col in zip(*steps.values())]
        prior_total = sum(pooled) + MIN_COUNT * N_BINS

        def probabilities(step):
            bins = steps.get(step) or [0.0] * N_BINS
            total = sum(bins) + PRIOR
            return [(n + PRIOR * (p + MIN_COUNT) / prior_total) / total for n, p in zip(bins, pooled)]

        by_step = [probabilities(s) for s in range(LAST_STEP + 1)]
        tables = []
        for length in range(MAX_LENGTH + 1):
            low, rest = divmod(max(length - 1, 0), STEP)
            high, weight = min(low + 1, LAST_STEP), rest / STEP
            if high not in steps: weight = 0
            elif low not in steps: weight = 1
            tables.append([log((1 - weight) * a + weight * b) for a, b in zip(by_step[low], by_step[high])])
        return tables

    def table(self, base, length):
        """Log probabilities for errors -12 ... +12 bp and for any larger error."""
        return self._tables[base_class(base)][min(length, MAX_LENGTH)]

    def log_prob(self, base, length):
        """:return: function giving the log probability of a read length if the allele has this length"""
        return _log_prob(self.table(base, length), length)


def _log_prob(table, length):
    tail = table[OTHER] + log(MAX_ERROR)

    def f(read_length):
        error = read_length - length
        if -MAX_ERROR <= error <= MAX_ERROR:
            return table[error + MAX_ERROR]
        return tail - 2 * log(abs(error))
    return f


def score_lengths(base, groups, rates, phased=False):
    """
    Compare one allele length with two.

    :param base:   homopolymer base
    :param groups: list of {read length: reads}; for phased reads: haplotype 1, haplotype 2, ungrouped reads
    :param rates:  LengthRates
    :param phased: the first two groups were separated by SNPs
    :return:       LengthScore
    """
    reads = Counter()
    for group in groups: reads.update(group)
    if len(reads) == 1:
        return LengthScore(next(iter(reads)), None, None)

    candidates = sorted(reads, key=lambda a: (-reads[a], a))[:MAX_CANDIDATES]
    logs = {}
    for a in candidates:
        f = rates.log_prob(base, a)
        logs[a] = {r: f(r) for r in reads}
    single_score, single = max((sum(n * logs[a][r] for r, n in reads.items()), -a) for a in candidates)

    best = None
    for i, a in enumerate(candidates):
        for b in candidates[i + 1:]:
            pa, pb = logs[a], logs[b]
            either = {r: LOG_HALF + max(pa[r], pb[r]) + log1p(exp(-abs(pa[r] - pb[r])))
                      for r in (groups[2] if phased else reads)}
            if phased:
                rest = sum(n * either[r] for r, n in groups[2].items())
                for x, y in ((a, b), (b, a)):
                    s = sum(n * logs[x][r] for r, n in groups[0].items()) \
                        + sum(n * logs[y][r] for r, n in groups[1].items()) + rest
                    if best is None or s > best[0]: best = (s, x, y)
            else:
                s = sum(n * either[r] for r, n in reads.items())
                if best is None or s > best[0]: best = (s, *sorted((a, b)))
    return LengthScore(-single, best[1:], best[0] - single_score)


# ── alleles ───────────────────────────────────────────────────────────

def _longest_run(seq, base):
    """Start and end of the longest run of base (the first one if tied); (0, 0) if there is none."""
    return max((m.span() for m in re.finditer(f'{base}+', seq)), key=lambda run: run[1] - run[0], default=(0, 0))


def resize_run(seq, base, length):
    """
    Add or remove bases in the longest run of base until seq has the given length.

    :return: the new sequence ('<DEL>' for length 0), or None if the run is missing or too short for the change
    """
    if length == 0: return '<DEL>'
    if seq == '<DEL>': return base * length
    if len(seq) == length: return seq
    start, end = _longest_run(seq, base)
    run = end - start + length - len(seq)
    if start == end or run < 0: return None
    return seq[:start] + base * run + seq[end:]


def resize_alleles(base, alleles, lengths):
    """Resize every consensus sequence; if one of them cannot be resized, all are kept as they are."""
    resized = tuple(resize_run(seq, base, length) for seq, length in zip(alleles, lengths))
    return alleles if None in resized else resized


class InterruptedRates:
    """
    Error rates of a repeat interrupted by other bases, for its total length. The errors of all runs add up;
    a longer or shorter allele is assumed to differ in the longest run.
    """

    def __init__(self, rates, base, seq):
        """:param seq: consensus sequence of the repeat"""
        runs = sorted((m.end() - m.start() for m in re.finditer(f'{base}+', seq)), reverse=True)
        self.rates   = rates
        self.outside = len(seq) - runs[0]                         # bases outside the longest run
        self.others  = tuple(run for run in runs[1:] if run >= MIN_ERROR_RUN)

    def _table(self, base, longest):
        key = base_class(base), min(longest, MAX_LENGTH), self.others
        if key not in self.rates.combined:
            errors = np.exp(self.rates.table(base, longest)[:OTHER])
            for run in self.others:
                errors = np.convolve(errors, np.exp(self.rates.table(base, run)[:OTHER]))[MAX_ERROR:-MAX_ERROR]
            self.rates.combined[key] = np.log([*errors, 1 - errors.sum()]).tolist()
        return self.rates.combined[key]

    def log_prob(self, base, length):
        """See LengthRates.log_prob; length and read lengths include the other bases."""
        if length <= self.outside: return self.rates.log_prob(base, length)
        return _log_prob(self._table(base, length - self.outside), length)


def repeat_rates(base, alleles, rates):
    """
    Rates for a homopolymer locus: InterruptedRates if its consensus sequences are interrupted in the same way
    (equal number of bases outside the longest run), otherwise the rates for the whole length.
    """
    outside = set()
    for seq in alleles:
        start, end = _longest_run(seq, base)
        outside.add(0 if start == end else len(seq) - (end - start))
    if len(outside) > 1 or outside == {0}: return rates
    return InterruptedRates(rates, base, max(alleles, key=len))


def choose_lengths(base, groups, rates, min_gain, phased=False):
    """
    One or two allele lengths for a homopolymer.

    :param groups:   groups of read lengths, as in score_lengths
    :param rates:    from repeat_rates
    :param min_gain: score gain needed for two lengths
    :param phased:   the first two groups were separated by SNPs
    :return:         (length 1, length 2), equal for one length
    """
    score = score_lengths(base, [Counter(group) for group in groups], rates, phased=phased)
    return (score.single, score.single) if score.pair is None or score.gain < min_gain else score.pair


def phased_alleles(base, alleles, read_lengths, rates):
    """
    Alleles of a homopolymer whose reads were separated by SNPs. The error rates decide the lengths and whether
    the groups differ; the consensus sequences are kept except for the number of bases in their longest run.

    :param base:         homopolymer base
    :param alleles:      consensus sequences of haplotypes 1 and 2
    :param read_lengths: read lengths of haplotype 1, haplotype 2 and the ungrouped reads
    :param rates:        LengthRates
    :return:             sequences of haplotypes 1 and 2
    """
    lengths = choose_lengths(base, read_lengths, repeat_rates(base, alleles, rates), PHASED_GAIN, phased=True)
    return resize_alleles(base, alleles, lengths)


def unphased_lengths(base, consensus, read_lengths, rates):
    """
    Allele lengths for reads that no SNP separates.

    :param consensus: sequence built from all reads
    :return:          (length 1, length 2), equal for one length; and the rates used, for split_reads
    """
    rates = repeat_rates(base, (consensus,), rates)
    return choose_lengths(base, [read_lengths], rates, UNPHASED_GAIN), rates


def split_reads(base, read_lengths, lengths, rates):
    """
    Assign each read to the more likely of two allele lengths.

    :param read_lengths: list of read lengths
    :param lengths:      the two allele lengths
    :param rates:        from unphased_lengths
    :return:             two lists of indices into read_lengths
    """
    fit = [rates.log_prob(base, length) for length in lengths]
    second = [fit[1](r) > fit[0](r) for r in read_lengths]
    if len(set(second)) == 1:                                     # one-sided errors: use the nearest length
        second = [abs(r - lengths[1]) < abs(r - lengths[0]) for r in read_lengths]
    return tuple([i for i, s in enumerate(second) if s is side] for side in (False, True))


# ── learning ──────────────────────────────────────────────────────────

def _add(counts, base, length, read_length, n):
    error = read_length - length
    counts[base_class(base), length][error + MAX_ERROR if -MAX_ERROR <= error <= MAX_ERROR else OTHER] += n


def anchored_rates(loci):
    """Error rates measured against the reference length. loci: list of (base, reference length, {read length: reads})"""
    counts = defaultdict(lambda: [0.0] * N_BINS)
    for base, ref_length, reads in loci:
        for r, n in reads.items(): _add(counts, base, ref_length, r, n)
    return LengthRates(counts)


def learn_rates(loci):
    """Anchored rates, then one round measured against the lengths called with them."""
    rates  = anchored_rates(loci)
    counts = defaultdict(lambda: [0.0] * N_BINS)
    for base, _, reads in loci:
        score = score_lengths(base, [reads], rates)
        if score.pair is None or score.gain < LEARN_GAIN:
            for r, n in reads.items(): _add(counts, base, score.single, r, n)
            continue
        a, b = score.pair
        fa, fb = rates.log_prob(base, a), rates.log_prob(base, b)
        for r, n in reads.items():                                # share each read between the two alleles
            share = 1 / (1 + exp(max(-50, min(50, fb(r) - fa(r)))))
            _add(counts, base, a, r, n * share)
            _add(counts, base, b, r, n * (1 - share))
    return LengthRates(counts)


# ── collecting read lengths ───────────────────────────────────────────

def find_homopolymers(seq, offset):
    """
    Reference homopolymers with no other repeat within 5 bp and with sequence on both sides.

    :return: list of (start, end, base), 0-based half-open
    """
    found, last_end = [], -READ_FLANK
    for m in REPEATS.finditer(seq):
        start, end = m.span()
        unit = m[3]
        if unit:
            if len(set(unit)) == 1 or end - start < 9: continue
            k = 0
            while end < len(seq) and seq[end] == unit[k % len(unit)]:      # partial last copy
                end += 1; k += 1
        isolated = start >= last_end + 5 and start > 0 and end < len(seq)
        last_end = end if isolated else max(last_end, end)
        if isolated and not unit:
            found.append((offset + start, offset + end, m[1][0]))
    return found


def read_lengths(cigar, read_start, starts, ends):
    """
    Read bases between the reference base before and the one after each repeat.

    :param cigar:        pysam cigartuples
    :param read_start:   reference start of the alignment
    :param starts, ends: sorted repeat coordinates inside the alignment
    :return:             list of lengths; None if either neighbouring base is not aligned
    """
    block_ref, block_len, block_query = [], [], []
    ref, query = read_start, 0
    for op, n in cigar:
        if op in (0, 7, 8):
            block_ref.append(ref); block_len.append(n); block_query.append(query)
            ref += n; query += n
        elif op in (2, 3): ref += n
        elif op in (1, 4): query += n

    def query_position(pos):
        i = bisect_right(block_ref, pos) - 1
        if i < 0 or pos >= block_ref[i] + block_len[i]: return None
        return block_query[i] + pos - block_ref[i]

    lengths = []
    for start, end in zip(starts, ends):
        left, right = query_position(start - 1), query_position(end)
        lengths.append(None if left is None or right is None else right - left - 1)
    return lengths


def covered_contigs(aln, path):
    """Diploid contigs that have alignments: numbered chromosomes, or every non-sex contig if none is numbered."""
    if aln.is_cram:                                               # CRAM indexes store no read counts
        index = next((p for p in (f'{path}.crai', f'{os.path.splitext(path)[0]}.crai') if os.path.exists(p)), None)
        if index is None:
            names = list(aln.references)
        else:
            with gzip.open(index, 'rt') as fh:
                ids = {int(line.split('\t', 1)[0]) for line in fh}
            names = [aln.get_reference_name(i) for i in sorted(ids) if i >= 0]
    else:
        names = [s.contig for s in aln.get_index_statistics() if s.mapped]
    numbered = [c for c in names if NUMBERED.match(c)]
    return numbered or [c for c in names if c.upper().removeprefix('CHR') not in NOT_DIPLOID]


def genome_windows(contigs, lengths):
    """All windows of the contigs, in a fixed scattered order."""
    windows = [(zlib.crc32(f'{c}:{p}'.encode()), c, p)
               for c in contigs for p in range(0, lengths[c] - WINDOW, WINDOW)]
    return ((c, p) for _, c, p in sorted(windows))


def catalog_windows(regions, contigs):
    """Windows that hold catalog loci, in the same kind of order."""
    windows = set()
    with pysam.TabixFile(regions) as tbx:
        for c in sorted(set(contigs) & set(tbx.contigs)):
            for row in tbx.fetch(c):
                fields = row.split('\t', 3)
                windows.add((c, (int(fields[1]) + int(fields[2])) // 2 // WINDOW * WINDOW))
    return iter(sorted(windows, key=lambda w: (zlib.crc32(f'{w[0]}:{w[1]}'.encode()), w)))


def window_loci(aln, ref, contig, start, map_qual):
    """Usable homopolymers of one window: list of (base, reference length, {read length: reads})"""
    end     = min(start + WINDOW, ref.get_reference_length(contig))
    repeats = find_homopolymers(ref.fetch(contig, start, end).upper(), start)
    if not repeats: return []

    starts, ends = [r[0] for r in repeats], [r[1] for r in repeats]
    counts = [Counter() for _ in repeats]
    used   = 0
    for read in aln.fetch(contig, start, end):
        if read.mapping_quality < map_qual or read.flag & SKIP_FLAGS or not read.cigartuples: continue
        used += 1
        if used > MAX_WINDOW_READS: break
        i = bisect_left(starts, read.reference_start + READ_FLANK)
        j = bisect_left(ends, read.reference_end - READ_FLANK)
        if j <= i: continue
        for k, length in enumerate(read_lengths(read.cigartuples, read.reference_start, starts[i:j], ends[i:j]), i):
            if length is not None: counts[k][length] += 1
    return [(base, e - s, dict(c)) for (s, e, base), c in zip(repeats, counts) if sum(c.values()) >= MIN_LOCUS_READS]


def collect_loci(bam_file, aln_format, fasta, regions, target, map_qual):
    """
    Read lengths over reference homopolymers. Neither the threads nor --contigs change the result.

    :return: (loci, {'source': genome | catalogue, 'windows': windows searched})
    """
    options = {'format_options': CRAM_OPTIONS} if aln_format == 'rc' else {}
    with pysam.AlignmentFile(bam_file, aln_format, reference_filename=fasta, **options) as aln, pysam.FastaFile(fasta) as ref:
        lengths = dict(zip(ref.references, ref.lengths))
        contigs = [c for c in covered_contigs(aln, bam_file) if c in lengths]

        def search(windows, probe):
            loci, tried = [], 0
            for contig, start in windows:
                if tried >= MAX_WINDOWS or len(loci) >= target: break
                if probe and tried == PROBE_WINDOWS and len(loci) * MAX_WINDOWS < SPARSE_LOCI * PROBE_WINDOWS: break
                tried += 1
                loci += window_loci(aln, ref, contig, start, map_qual)
            return loci, tried

        loci, tried = search(genome_windows(contigs, lengths), True)
        info = {'source': 'genome', 'windows': tried}
        if len(loci) < min(SPARSE_LOCI, target):
            near, tried = search(catalog_windows(regions, contigs), False)
            if len(near) > len(loci):
                loci, info = near, {'source': 'catalogue', 'windows': tried}
    return loci, info


def has_homopolymers(regions, contigs):
    with pysam.TabixFile(regions) as tbx:
        return any(len(row.split('\t', 4)[3]) == 1 for c in contigs for row in tbx.fetch(c))


def header_lines(status, info=None, rates=None):
    """VCF header lines that describe the model."""
    if rates is None:
        details = ''.join(f',{k}={v}' for k, v in (info or {}).items())
        return [f'##hp_model=status={status}{details}']
    lines = [f'##hp_model=status={status},' + ','.join(f'{k}={v}' for k, v in info.items())]
    for base, steps in rates.reads.items():
        for step, reads in steps.items():
            if reads < 1: continue
            low, centre = step * STEP, step * STEP + 1
            size  = f'{low}+' if step == LAST_STEP else f'{low}-{low + STEP - 1}'
            table = rates.table(base[0], centre)
            shown = ','.join(f'{d:+d}:{100 * exp(table[d + MAX_ERROR]):.1f}' for d in range(-3, 4))
            lines.append(f'##hp_model_rates=base={"/".join(base)},length={size},reads={reads:.0f},percent_by_error_bp={shown}')
    return lines


def prepare_model(bam_file, args):
    """
    Learn the homopolymer error rates of one sample, as requested by --hp-model.

    :return: (LengthRates or None, VCF header lines)
    """
    if args.hp_model == 'off' or args.amplicon:
        return None, header_lines('off')
    if not has_homopolymers(args.regions, args.contigs):
        return None, header_lines('not_needed')

    print('Learning homopolymer length errors from the sample...', file=sys.stderr)
    loci, info = collect_loci(bam_file, args.aln_format, args.fasta, args.regions, args.hp_model_loci, args.map_qual)
    info = {'loci': len(loci), 'reads': sum(sum(c.values()) for _, _, c in loci), **info}
    if len(loci) < MIN_LOCI:
        print(f'Too few homopolymers to learn from ({len(loci)}; at least {MIN_LOCI} are needed). '
              'Homopolymers are genotyped without the length model.', file=sys.stderr)
        return None, header_lines('too_few_loci', info)
    if len(loci) < WARN_LOCI:
        print(f'Warning: homopolymer length errors were learned from only {len(loci)} homopolymers '
              f'(at least {WARN_LOCI} are recommended).', file=sys.stderr)
    else:
        print(f'Learned from {len(loci)} homopolymers and {info["reads"]} read lengths.', file=sys.stderr)
    rates = learn_rates(loci)
    return rates, header_lines('learned', info, rates)
