from dataclasses import dataclass

import pysam

from ATARVA.process_softclips import align_sequences, generate_md_tag, generate_cs_tag
from ATARVA.process_softclips import _cigar_tuples, _cigar_string, _collapse_mismatches
from ATARVA.process_softclips import join_cigars, join_mdtags, join_cstags, valid_md, valid_cs

import re


def flip_cigar(cigar: str) -> str:
    """
    Flip a CIGAR string so that the roles of target and query are swapped
    (i.e. convert a target-referenced CIGAR into a query-referenced one,
    or vice versa).

    In CIGAR notation:
      - 'D' (deletion) = target has a base, query doesn't  -> becomes 'I'
      - 'I' (insertion) = query has a base, target doesn't -> becomes 'D'
      - 'M', '=', 'X', 'S', 'H', 'N', 'P' consume both / are symmetric
        and stay the same.

    Example:
        >>> flip_cigar("5M2D3M1I4M")
        '5M2I3M1D4M'
    """
    swap = {'D': 'I', 'I': 'D'}

    ops = re.findall(r'(\d+)([MIDNSHP=X])', cigar)
    if not ops:
        raise ValueError(f"Invalid CIGAR string: {cigar!r}")

    flipped = ''.join(f"{length}{swap.get(op, op)}" for length, op in ops)
    return flipped


def _query_length(cigartuples: list[tuple[int, int]]):
    query_length = 0
    for op, length in cigartuples:
        if op in (0, 1, 4, 5, 7, 8): # M/I/S/=/X consume query
            query_length += length
    return query_length


@dataclass(slots=True)
class SupplementaryAlignment:
    """Keep alignment geometry and retain the original BAM record only if it can supply the full query."""

    reference_start: int
    reference_end: int
    ref_end: int
    query_source: pysam.AlignedSegment | None
    cigar: list[tuple[int, int]] | None

    @classmethod
    def from_read(cls, read, cigar, query_source):
        if query_source.query_length != _query_length(cigar):
            query_source = None
        return cls(read.reference_start, read.reference_end, getattr(read, 'ref_end', read.reference_end),
                   query_source, None if query_source is read else cigar)

    @property
    def cigartuples(self):
        return self.query_source.cigartuples if self.cigar is None else self.cigar


def _ref_length(cigartuples: list[tuple[int, int]]):
    ref_length = 0
    for op, length in cigartuples:
        if op in (0, 2, 3, 7, 8): # M/D/N/=/X consume reference
            ref_length += length
    return ref_length


def _trim_upcigar(cigar_tuples, qpos, rpos, repflank_start, repflank_end):
    """
    Trim the CIGAR from upstream to exclude repeat coords.

    :param cigar_tuples: list of tuples representing the CIGAR string
    :param qpos: query position
    :param rpos: reference position
    :param repflank_start: start position of the repeat flank
    """

    for idx, (op, length) in enumerate(cigar_tuples):
        if op == 4 or op == 5: qpos += length # soft clip
        if op == 1: qpos += length # insertion
        if op == 2: # deletion
            for _ in range(length):
                if _ == 0:
                    if rpos >= repflank_end:
                        trimmed_cigar = [(2, length)] + cigar_tuples[idx+1:]
                        return rpos, qpos, trimmed_cigar
                rpos += 1
                if rpos >= repflank_end:
                    trimmed_cigar = [(2, length - (_ + 1))] + cigar_tuples[idx+1:]
                    return rpos, qpos, trimmed_cigar

        if op == 0:
            for _ in range(length):
                if _ == 0:
                    if rpos >= repflank_end:
                        trimmed_cigar = [(0, length)] + cigar_tuples[idx+1:]
                        return rpos, qpos, trimmed_cigar
                rpos += 1
                qpos += 1
                if rpos >= repflank_end:
                    trimmed_cigar = [(0, length - (_ + 1))] + cigar_tuples[idx+1:]
                    return rpos, qpos, trimmed_cigar


def _trim_downcigar(cigar_tuples, qpos, rpos, repflank_start, repflank_end):
    """
    Trim the CIGAR from downstream to exclude repeat coords.

    :param cigar_tuples: list of tuples representing the CIGAR string
    :param qpos: query position
    :param rpos: reference position
    :param repflank_end: end position of the repeat flank
    """

    for idx, (op, length) in enumerate(cigar_tuples[::-1]):
        if op == 4 or op == 5: qpos -= length # soft clip
        if op == 1: qpos -= length # insertion
        if op == 2: # deletion
            for _ in range(length):
                if _ == 0:
                    if rpos <= repflank_start:
                        trimmed_cigar = cigar_tuples[:len(cigar_tuples) - (idx + 1)] + [(2, length)]
                        return rpos, qpos, trimmed_cigar
                rpos -= 1
                if rpos <= repflank_start:
                    trimmed_cigar = cigar_tuples[:len(cigar_tuples) - (idx + 1)] + [(2, length - (_ + 1))]
                    return rpos, qpos, trimmed_cigar

        if op == 0:
            for _ in range(length):
                if _ == 0:
                    if rpos <= repflank_start:
                        trimmed_cigar = cigar_tuples[:len(cigar_tuples) - (idx + 1)] + [(0, length)]
                        return rpos, qpos, trimmed_cigar
                rpos -= 1
                qpos -= 1
                if rpos <= repflank_start:
                    trimmed_cigar = cigar_tuples[:len(cigar_tuples) - (idx + 1)] + [(0, length - (_ + 1))]
                    return rpos, qpos, trimmed_cigar


def _conf_downpos(cigar_tuples, rpos, qpos, length_threshold=30):

    for idx, (op, length) in enumerate(cigar_tuples[::-1]):
        if op == 4 or op == 5: qpos -= length # soft clip
        if op == 1: qpos -= length # insertion
        if op == 2: rpos -= length # deletion

        if op == 0:
            if length >= length_threshold:  # match
                trimmed_cigar = cigar_tuples[:len(cigar_tuples) - idx] + [(0, length - length_threshold)]
                return rpos - length_threshold, qpos -  length_threshold, trimmed_cigar
            rpos -= length
            qpos -= length

    best_match_score = 0
    best_match_rpos  = -1
    best_match_qpos  = -1
    best_match_cigar = None
    aln_length = 0
    aln_score  = 0
    prev_op = None

    for idx, op, length in enumerate(cigar_tuples[::-1]):

        if op == 4 or op == 5: qpos -= length # soft clip

        if op == 1: # insertion
            for _ in range(length):
                qpos -= 1
                if aln_length < length_threshold:
                    aln_length += 1
                    aln_score  -= 1
                    prev_op = 1
                else:
                    if prev_op == 0: aln_score -= 1
                    else: aln_score += 1
                    aln_score -= 1
                    prev_op = 1
                    if aln_score > best_match_score:
                        best_match_score = aln_score
                        best_match_rpos = rpos
                        best_match_qpos = qpos
                        best_match_cigar = cigar_tuples[:len(cigar_tuples) - (idx + 1)] + [(1, length - (_ + 1))]

        if op == 2: # deletion
            for _ in range(length):
                rpos -= 1
                if aln_length < length_threshold:
                    aln_length += 1
                    aln_score  -= 1
                    prev_op = 2
                else:
                    if prev_op == 0: aln_score -= 1
                    else: aln_score += 1
                    aln_score -= 1
                    prev_op = 2
                    if aln_score > best_match_score:
                        best_match_score = aln_score
                        best_match_rpos = rpos
                        best_match_qpos = qpos
                        best_match_cigar = cigar_tuples[:len(cigar_tuples) - (idx + 1)] + [(2, length - (_ + 1))]

        if op == 0: # match
            for _ in range(length):
                rpos -= 1
                qpos -= 1
                if aln_length < length_threshold:
                    aln_length += 1
                    aln_score  += 1
                    prev_op = 0
                else:
                    if prev_op == 0: aln_score -= 1
                    else: aln_score -= 1
                    aln_score += 1
                    prev_op = 0
                    if aln_score > best_match_score:
                        best_match_score = aln_score
                        best_match_rpos = rpos
                        best_match_qpos = qpos
                        best_match_cigar = cigar_tuples[:len(cigar_tuples) - (idx + 1)] + [(0, length - (_ + 1))]

    return best_match_rpos, best_match_qpos, best_match_cigar


def _conf_uppos(cigar_tuples, rpos, qpos, length_threshold=30):

    for idx, (op, length) in enumerate(cigar_tuples):
        if op == 4 or op == 5: qpos += length # soft clip
        if op == 1: qpos += length # insertion
        if op == 2: rpos += length # deletion

        if op == 0:
            if length >= length_threshold:  # match
                trimmed_cigar = [(0, length - length_threshold)] + cigar_tuples[idx+1:]
                return rpos + length_threshold, qpos + length_threshold, trimmed_cigar
            rpos += length
            qpos += length

    best_match_score = 0
    best_match_rpos  = -1
    best_match_qpos  = -1
    best_match_cigar = None
    aln_length = 0
    aln_score  = 0
    prev_op = None

    for idx, op, length in enumerate(cigar_tuples):

        if op == 4 or op == 5: qpos += length # soft clip

        if op == 1: # insertion
            for _ in range(length):
                qpos += 1
                if aln_length < length_threshold:
                    aln_length += 1
                    aln_score  -= 1
                    prev_op = 1
                else:
                    if prev_op == 0: aln_score -= 1
                    else: aln_score += 1
                    aln_score -= 1
                    prev_op = 1
                    if aln_score > best_match_score:
                        best_match_score = aln_score
                        best_match_rpos = rpos
                        best_match_qpos = qpos
                        best_match_cigar = [(1, length - (_ + 1))] + cigar_tuples[idx + 1:]

        if op == 2: # deletion
            for _ in range(length):
                rpos += 1
                if aln_length < length_threshold:
                    aln_length += 1
                    aln_score  -= 1
                    prev_op = 2
                else:
                    if prev_op == 0: aln_score -= 1
                    else: aln_score += 1
                    aln_score -= 1
                    prev_op = 2
                    if aln_score > best_match_score:
                        best_match_score = aln_score
                        best_match_rpos = rpos
                        best_match_qpos = qpos
                        best_match_cigar = [(2, length - (_ + 1))] + cigar_tuples[idx + 1:]

        if op == 0: # match
            for _ in range(length):
                rpos += 1
                qpos += 1
                if aln_length < length_threshold:
                    aln_length += 1
                    aln_score  += 1
                    prev_op = 0
                else:
                    if prev_op == 0: aln_score -= 1
                    else: aln_score -= 1
                    aln_score += 1
                    prev_op = 0
                    if aln_score > best_match_score:
                        best_match_score = aln_score
                        best_match_rpos = rpos
                        best_match_qpos = qpos
                        best_match_cigar = [(0, length - (_ + 1))] + cigar_tuples[idx + 1:]

    return best_match_rpos, best_match_qpos, best_match_cigar


def _collapse_matches(cigar, match_char='M'):
    """
    collapse matches within matches in CIGAR string

    :param cigar: CIGAR string (e.g., "10M1I5M8M")
    :param match_char: character to represent matches (e.g., 'M' or '=')

    :return collapsed CIGAR string
    """

    length = ''
    prev_op  = None

    match_length = 0
    new_cigar = ''

    for c in cigar:
        if c.isdigit():
            length += c
            continue
        else:
            if c == match_char:
                match_length += int(length)
            else:
                if match_length > 0:
                    new_cigar += f'{match_length}{match_char}'
                    match_length = 0
                new_cigar += f'{length}{c}'
            length = ''
    if match_length > 0:
        new_cigar += f'{match_length}{match_char}'

    return new_cigar


def process_upstreamsa(cooper, ref, read, sa_read, repeat_flank_start, repeat_flank_end):
    """
    Process the supplementary alignments of a read to check if any of them cover the locus of interest.
    """

    sa_cigar = sa_read.cigartuples
    sa_startclip = 0
    if sa_cigar[0][0] == 4 or sa_cigar[0][0] == 5:
        sa_startclip = sa_cigar[0][1]
    read_startclip = 0
    if read.cigartuples[0][0] == 4 or read.cigartuples[0][0] == 5:
        read_startclip = read.cigartuples[0][1]
    if sa_startclip >= read_startclip: return False

    end_softclip = 0
    if read.cigartuples[-1][0] == 4:
        end_softclip = read.cigartuples[-1][1]

    query_len = _query_length(read.cigartuples)
    if query_len != _query_length(sa_cigar):
        return False
    if read.ref_end <= sa_read.ref_end: return False

    query_source    = read.query_source
    query_qualities = read.query_qualities if query_source.query_length == query_len else None
    if query_qualities is None:
        query_source = sa_read.query_source
        if query_source is None:
            return False
        query_qualities = query_source.query_qualities
        if query_qualities is None:
            return False
    query_seq = query_source.query_sequence

    flank = 0
    result_up   = _trim_upcigar(read.cigartuples, 0, read.ref_start, repeat_flank_start-flank, repeat_flank_end+flank)
    result_down = _trim_downcigar(sa_cigar, query_len, sa_read.reference_end, repeat_flank_start-flank, repeat_flank_end+flank)
    if result_up is None or result_down is None:
        return False
    
    pa_rpos, pa_qpos, pa_trimmed_cigar = result_up
    sa_rpos, sa_qpos, sa_trimmed_cigar = result_down

    sa_conf_rpos, sa_conf_qpos, sa_conf_cigar = sa_rpos, sa_qpos, sa_trimmed_cigar
    pa_conf_rpos, pa_conf_qpos, pa_conf_cigar = pa_rpos, pa_qpos, pa_trimmed_cigar

    sa_target = ref.fetch(cooper.chrom, sa_conf_rpos, pa_conf_rpos)
    sa_query  = query_seq[sa_conf_qpos:pa_conf_qpos]
    if sa_conf_qpos >= pa_conf_qpos:
        return False

    sa_cigarstring, score = align_sequences(sa_query, sa_target) # faster if the the query is shorter
    pa_conf_cigarstring   = _cigar_string(pa_conf_cigar)
    joined_cigar = f'{sa_conf_qpos}S' + join_cigars(sa_cigarstring, pa_conf_cigarstring)

    if query_source is not read.query_source:
        read.query_sequence  = query_seq
        read.query_qualities = query_qualities
        read.query_source    = query_source
    if '=' not in read.cigarstring:
        joined_cigar = joined_cigar.replace('=', 'M').replace('X', 'M')
    if 'X' not in read.cigarstring:
        joined_cigar = joined_cigar.replace('=', 'M').replace('X', 'M')
        match_char = 'M' if '=' not in read.cigarstring else '='
        joined_cigar = _collapse_matches(joined_cigar, match_char)

    read.cigarstring = joined_cigar
    read.cigartuples = _cigar_tuples(joined_cigar)
    read.ref_start   = sa_conf_rpos
    read.query_start = sa_conf_qpos
    if read.has_tag('MD'):
        sa_mdtag    = generate_md_tag(sa_cigarstring, sa_target, sa_query)
        qseq        = query_seq[pa_conf_qpos:-end_softclip] if end_softclip > 0 else query_seq[pa_conf_qpos:]
        pa_mdtag    = generate_md_tag(_cigar_string(pa_conf_cigar), ref.fetch(cooper.chrom, pa_conf_rpos, read.ref_end), qseq)
        read.md_tag = join_mdtags(sa_mdtag, pa_mdtag)
        valid = valid_md(read.md_tag, joined_cigar)
        assert valid, f"Invalid MD tag: {read.md_tag} for CIGAR: {joined_cigar}"
    if read.has_tag('cs'):
        sa_cstag = generate_cs_tag(sa_query, sa_target, sa_cigarstring)
        qseq     = query_seq[pa_conf_qpos:-end_softclip] if end_softclip > 0 else query_seq[pa_conf_qpos:]
        pa_cstag = generate_cs_tag(qseq, ref.fetch(cooper.chrom, pa_conf_rpos, read.ref_end), pa_conf_cigarstring)
        read.cs_tag = join_cstags(sa_cstag, pa_cstag)
        valid = valid_cs(read.cs_tag, joined_cigar)
        assert valid, f"Invalid CS tag: {read.cs_tag} for CIGAR: {joined_cigar}"

    return True
