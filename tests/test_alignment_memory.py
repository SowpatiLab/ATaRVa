from contextlib import contextmanager
import gzip
from types import SimpleNamespace
from weakref import WeakSet

import pytest

from ATARVA import consensus, locus_utils, realignment
from ATARVA.debug_log import DebugLog


@pytest.mark.parametrize('fail', [False, True])
def test_ssw_query_profile_is_destroyed(monkeypatch, fail):
    profile = object()
    destroyed = []
    library = SimpleNamespace(
        ssw_init=lambda *args: profile,
        init_destroy=destroyed.append,
    )

    def align_one(ssw, query_profile, *args):
        assert query_profile is profile
        if fail:
            raise RuntimeError('alignment failed')
        return 80, 0, 0, 39, 0, 39, -1, 1, [40 << 4]

    monkeypatch.setattr(realignment.ssw_lib, 'CSsw', lambda path: library)
    monkeypatch.setattr(realignment.pyssw, 'align_one', align_one)
    args = realignment.Inputs('ACGT' * 10, 'ACGT' * 10)
    if fail:
        with pytest.raises(RuntimeError, match='alignment failed'):
            realignment.stripSW(args, False)
    else:
        assert realignment.stripSW(args, False) == [80, 0, 0, 39, 0, 39, '40M']
    assert destroyed == [profile]


@pytest.mark.parametrize('limit', ['SSW_TRACE_INT_MAX', 'SSW_SCORE_MAX'])
def test_ssw_unsafe_trace_uses_parasail(monkeypatch, limit):
    # Exercise traceback overflow and score saturation with small sequences.
    monkeypatch.setattr(realignment, limit, 1)

    def no_native_trace(*args):
        pytest.fail('unsafe dimensions reached SSW')

    monkeypatch.setattr(realignment, '_ssw_trace', no_native_trace)
    args = realignment.Inputs('TTACGTTGCAGG', 'CCACGCTGCAAA')
    assert realignment.stripSW(args, False) == [12, 0, 2, 9, 2, 9, '8M']
    assert realignment.stripSW(args, True) == ('|||*||||', [2, 9])


def test_insertion_fit_uses_parasail_for_short_insert(monkeypatch):
    def no_native_trace(*args):
        pytest.fail('insertion fit reached SSW')

    monkeypatch.setattr(realignment, '_ssw_trace', no_native_trace)
    cooper = SimpleNamespace(ref=SimpleNamespace(fetch=lambda *_: 'ACGT'))
    locus = SimpleNamespace(chrom='chr1', start=10, end=14, motif='ACGT')
    assert locus_utils._check_insertion_fit(cooper, [('chr1', 10, 14, 'ACGT')], 'ACGT' * 10, locus)


def test_insertion_fit_aligns_at_30kb(monkeypatch):
    def align(args, case, *, force_parasail):
        assert force_parasail and not case
        assert len(args.query) == len(args.target) == 30_000
        return [60_000, 0, 0, 29_999, 0, 29_999, '30000M']

    monkeypatch.setattr(locus_utils, 'stripSW', align)
    cooper = SimpleNamespace(ref=SimpleNamespace(fetch=lambda *_: 'ACGT'))
    locus = SimpleNamespace(chrom='chr1', start=10, end=14, motif='ACGT')
    assert locus_utils._check_insertion_fit(cooper, [('chr1', 10, 14, 'ACGT')], 'A' * 30_000, locus)


def test_insertion_fit_logs_candidate_matches_and_winner(tmp_path):
    path = tmp_path / 'sample_debug.log.gz'
    logger = DebugLog(path)
    locus = SimpleNamespace(chrom='chr1', start=10, end=18, motif='ACGCTGCA')
    neighbors = [('chr1', 20, 28, 'ACGTTGCA'), ('chr1', 10, 18, 'ACGCTGCA')]
    reference = {10: 'ACGCTGCA', 20: 'ACGTTGCA'}
    cooper = SimpleNamespace(ref=SimpleNamespace(fetch=lambda chrom, start, end: reference[start]), logger=logger)
    try:
        with logger.locus('chr1:10-18-ACGCTGCA'):
            assert locus_utils._check_insertion_fit(cooper, neighbors, 'ACGCTGCA', locus, insertion_pos=19)
    finally:
        logger.close()

    with gzip.open(path, 'rt') as log:
        text = log.read()
    assert '[Flank insertions]\n    Insertion fit for 8 bp at chr1:19' in text
    assert 'chr1:20-28-ACGTTGCA | Aligned identity 87.5% | Insertion matched 87.5% | Score 12' in text
    assert 'chr1:10-18-ACGCTGCA | Aligned identity 100.0% | Insertion matched 100.0% | Score 16' in text
    assert 'Maximum-match locus chr1:10-18-ACGCTGCA (score 16)' in text


def test_oversize_insertion_uses_first_repeat_and_logs_assignment(caplog):
    import logging

    logger = logging.getLogger(__name__)
    cooper = SimpleNamespace(args=SimpleNamespace(debug_mode=True), logger=logger)
    neighbors = [('chr1', 10, 14, 'ACGT'), ('chr1', 20, 24, 'TGCA')]
    first = SimpleNamespace(chrom='chr1', start=10, end=14, motif='ACGT')
    second = SimpleNamespace(chrom='chr1', start=20, end=24, motif='TGCA')
    insertion = 'A' * 30_001
    with caplog.at_level(logging.DEBUG, logger=logger.name):
        assert not locus_utils._check_insertion_fit(cooper, [], insertion, first)
        assert not locus_utils._check_insertion_fit(cooper, neighbors, insertion, second)
        assert locus_utils._check_insertion_fit(cooper, neighbors, insertion, first)
    assert len(caplog.messages) == 1
    assert 'chr1:10-14-ACGT;Assigned 30001 bp insertion' in caplog.messages[0]


def test_large_poa_releases_aligner_before_unlocking(monkeypatch):
    live = WeakSet()

    class Aligner:
        def __init__(self, cons_algrm):
            assert cons_algrm == 'MF'
            live.add(self)

        def msa(self, seqs, out_cons, out_msa):
            assert seqs == ['ACGT', 'ACGT']
            assert out_cons and not out_msa
            return SimpleNamespace(cons_seq=['ACGT'])

    @contextmanager
    def lock():
        yield
        assert not live

    monkeypatch.setattr(consensus.pa, 'msa_aligner', Aligner)
    monkeypatch.setattr(consensus, 'large_alignment', lock)
    monkeypatch.setattr(consensus, 'MAX_CACHED_POA_CELLS', 32)
    cache = {}
    assert consensus.consensus_seq_poa(['ACGT', 'ACGT'], False, cache) == 'ACGT'
    assert not cache
