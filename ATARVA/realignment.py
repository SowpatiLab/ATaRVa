import ctypes    as ct
import os, sys
from   itertools import groupby
import parasail

import ATARVA.pyssw   as pyssw
import ATARVA.ssw_lib as ssw_lib
from   ATARVA.alignment_memory import large_alignment

SSW_TRACE_LOCK_BYTES = 1024**3  # 1 GiB, the threshold for using a byte per traceback cell
SSW_TRACE_INT_MAX = (1 << 31) - 1
SSW_SCORE_MAX = (1 << 15) - 1


def suppress_stderr():
    """Redirects stderr to /dev/null to suppress C++ error messages."""
    sys.stderr.flush()
    with open(os.devnull, 'wb') as devnull:
        os.dup2(devnull.fileno(), sys.stderr.fileno())


def restore_stderr(original_stderr):
    """Restores the original stderr after suppression."""
    try:
        os.dup2(original_stderr, sys.stderr.fileno())
    finally:
        os.close(original_stderr)


class Inputs:
    def __init__(self, target, query):
        # self.sLibPath = 'Complete_Striped_Smith_Waterman_Library/src'  # Set your libssw.so path
        self.sLibPath = False # Set your libssw.so path
        self.nMatch = 2
        self.nMismatch = 2
        self.nOpen = 3
        self.nExt = 1
        self.bProtein = False
        self.sMatrix = ''  # Set your matrix file if needed
        self.bPath = True  # False
        self.nThr = 0
        self.bBest = True
        self.bSam = True  # False
        self.bHeader = False
        self.target = target  # Set your target file path
        self.query = query  # Set your query file path


def stripSW(args, case, *, force_parasail=False):
    """
    Return a local alignment with inclusive target and query endpoints.

    :param args: Inputs object containing the target and query sequences
    :param case: boolean indicating the type of return value
    :param force_parasail: boolean indicating whether to force the use of Parasail
    :return: alignment results
    """

    query_len, target_len = len(args.query), len(args.target)
    if not query_len or not target_len:
        return ('', [-1, -1]) if case else [0, 0, -1, -1, -1, -1, '']

    # SSW doubles its band up to the aligned length. The bundled library
    # computes (2 * band + 1) * query_length * 3 with signed 32-bit arithmetic.
    max_band    = max(query_len, target_len)
    trace_bytes = (2 * max_band + 1) * query_len * 3
    # Its SIMD scores also saturate at INT16_MAX, which can invalidate traceback.
    use_parasail = (
        trace_bytes > SSW_TRACE_INT_MAX
        or min(query_len, target_len) * args.nMatch >= SSW_SCORE_MAX
    )
    trace = _parasail_trace if use_parasail or force_parasail else _ssw_trace
    if use_parasail or trace_bytes >= SSW_TRACE_LOCK_BYTES:
        with large_alignment():
            return trace(args, case)
    return trace(args, case)


def _ssw_trace(args, case):
    alphabet = 'ACGTN'
    encoded_bases = {base: i for i, base in enumerate(alphabet)}
    encoded_bases.update({base.lower(): i for i, base in enumerate(alphabet)})
    scores = [
        0 if a == 'N' or b == 'N' else args.nMatch if a == b else -args.nMismatch
        for a in alphabet for b in alphabet
    ]
    ssw = ssw_lib.CSsw(args.sLibPath)

    query, target = args.query, args.target
    query_nums = pyssw.to_int(query, alphabet, encoded_bases)
    target_nums = pyssw.to_int(target, alphabet, encoded_bases)
    matrix = (len(scores) * ct.c_int8)(*scores)
    profile = ssw.ssw_init(query_nums, ct.c_int32(len(query)), matrix, len(alphabet), 2)
    if not profile:
        raise MemoryError('SSW could not allocate a query profile')
    mask_len = len(query) // 2

    try:
        if mask_len < 15:
            original_stderr = os.dup(sys.stderr.fileno())
            try:
                suppress_stderr()
                res = pyssw.align_one(ssw, profile, target_nums, len(target), args.nOpen, args.nExt, 2, mask_len)
            finally:
                restore_stderr(original_stderr)
        else:
            res = pyssw.align_one(ssw, profile, target_nums, len(target), args.nOpen, args.nExt, 2, mask_len)
    finally:
        ssw.init_destroy(profile)

    cigar, _, aligned, _ = pyssw.buildPath(query, target, res[4], res[2], res[8])
    if case:
        return aligned, [res[4], res[5]]
    return [*res[:6], cigar]


def _parasail_trace(args, case):
    """Use a byte per traceback cell and 32-bit scores for long alignments."""
    matrix = parasail.matrix_create('ACGT', args.nMatch, -args.nMismatch)
    result = parasail.sw_trace(args.query, args.target, args.nOpen, args.nExt, matrix)
    if result.score <= 0:
        return ('', [-1, -1]) if case else [0, 0, -1, -1, -1, -1, '']

    traceback = result.traceback
    query, target = traceback.query, traceback.ref
    query_begin = result.end_query + 1 - (len(query) - query.count('-'))
    target_begin = result.end_ref + 1 - (len(target) - target.count('-'))
    if case:
        aligned = ''.join(' ' if '-' in (q, t) else '|' if q == t else '*' for q, t in zip(query, target))
        return aligned, [query_begin, result.end_query]

    # SSW represents both matches and mismatches with M.
    ops = ('D' if q == '-' else 'I' if t == '-' else 'M' for q, t in zip(query, target))
    cigar = ''.join(f'{sum(1 for _ in run)}{op}' for op, run in groupby(ops))
    # Parasail does not supply SSW's masked second-best score.
    return [result.score, 0, target_begin, result.end_ref, query_begin, result.end_query, cigar]
