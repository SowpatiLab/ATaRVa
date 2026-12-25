from contextlib import contextmanager
import gzip
from threading import Event, Lock, Thread, current_thread
from types import SimpleNamespace
from weakref import WeakSet

import pytest

from ATARVA import alignment_memory, consensus, locus_utils, realignment
from ATARVA.alignment_memory import PoaMemoryBudget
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
    monkeypatch.setattr(consensus, 'POA_LOCK_BYTES', 640)
    cache = {}
    assert consensus.consensus_seq_poa(['ACGT', 'ACGT'], False, cache) == 'ACGT'
    assert not cache


@pytest.mark.parametrize('length,read_count,selected,locked,cached', [
    (1999, 2, 2, False, True),    # Below the 8-million-cell cache cutoff
    (2000, 2, 2, False, False),   # At the cache cutoff
    (5181, 2, 2, False, False),   # Just below the 1 GiB lock threshold
    (5182, 2, 2, True, False),    # Just above the lock threshold
    (14654, 2, 2, True, False),   # Just below the default 8 GiB limit
    (12000, 3, 2, True, False),   # Full POA exceeds 8 GiB, but two reads fit
    (14655, 2, 0, False, False),  # Two reads no longer fit
], ids=['cached', 'temporary', 'below-lock', 'above-lock', 'full', 'subset', 'fallback'])
def test_default_poa_memory_thresholds(monkeypatch, length, read_count, selected, locked, cached):
    seq = 'A' * length
    calls = []
    locks = []

    @contextmanager
    def lock():
        locks.append(True)
        yield

    def align(seqs, **kwargs):
        calls.append(len(seqs))
        return SimpleNamespace(cons_seq=['POA'])

    # Exercise the real threshold decisions without allocating multi-GiB native matrices.
    monkeypatch.setattr(consensus, 'large_alignment', lock)
    monkeypatch.setattr(consensus.pa, 'msa_aligner', lambda **kwargs: SimpleNamespace(msa=align))
    cache = {}
    assert consensus.consensus_seq_poa([seq] * read_count, False, cache) == ('POA' if selected else seq)
    assert calls == ([selected] if selected else [])
    assert bool(locks) == locked
    assert bool(cache) == cached


def test_poa_subset_keeps_checking_reads_after_one_exceeds_budget():
    lengths = [40, 55, 60, 80, 100, 110, 160]
    seqs = ['A' * length for length in lengths]
    selected, estimated = consensus.select_poa_subset(seqs, lengths, 80, 192_000)
    assert [len(seq) for seq in selected] == [80, 40]
    assert estimated == 192_000


@pytest.mark.parametrize('total_bytes,limit_bytes,worker_limit_bytes', [
    (959_999_999, 0, 0),
    (960_000_000, 0, 0),
    (960_000_001, 1, 0),
    (960_008_001, 8001, 4000),
])
def test_fixed_poa_budget(total_bytes, limit_bytes, worker_limit_bytes):
    budget = PoaMemoryBudget(total_bytes, workers=2)
    assert budget.limit_bytes == limit_bytes
    assert budget.worker_limit_bytes == worker_limit_bytes


def test_poa_selects_subset_after_acquiring_exclusive_budget(monkeypatch):
    budget = PoaMemoryBudget(960_006_000, workers=2)
    lock = Lock()
    select_subset = consensus.select_poa_subset
    selected = []

    def observe_selection(seqs, lengths, median_len, limit_bytes):
        assert lock.locked()
        assert not budget._slots.acquire(block=False)
        assert limit_bytes == 6000
        return select_subset(seqs, lengths, median_len, limit_bytes)

    def align(seqs, **kwargs):
        assert lock.locked()
        selected.extend(seqs)
        return SimpleNamespace(cons_seq=['subset consensus'])

    monkeypatch.setattr(alignment_memory, 'large_alignment', lambda: lock)
    monkeypatch.setattr(consensus, 'worker_poa_budget', lambda: budget)
    monkeypatch.setattr(consensus, 'select_poa_subset', observe_selection)
    monkeypatch.setattr(consensus.pa, 'msa_aligner', lambda **kwargs: SimpleNamespace(msa=align))
    seqs = [base * 10 for base in 'TGCA']
    assert consensus.consensus_seq_poa(seqs, False, {}) == 'subset consensus'
    assert selected == ['A' * 10, 'C' * 10, 'G' * 10]
    assert not lock.locked()


def test_large_poa_waits_for_all_small_alignments(monkeypatch):
    budget = PoaMemoryBudget(960_008_000, workers=2)
    lock = Lock()
    large_admitted, large_running = Event(), Event()
    let_large_finish, small_waiting, small_running = Event(), Event(), Event()

    def run_large():
        with budget.alignment(4001):
            large_running.set()
            let_large_finish.wait(5)

    def run_small():
        with budget.alignment(4000):
            small_running.set()

    large_worker = Thread(target=run_large, daemon=True)
    small_worker = Thread(target=run_small, daemon=True)

    @contextmanager
    def observe_admission():
        if current_thread() is small_worker:
            small_waiting.set()
        with lock:
            if current_thread() is large_worker:
                large_admitted.set()
            yield

    monkeypatch.setattr(alignment_memory, 'large_alignment', observe_admission)
    try:
        with budget.alignment(4000):
            with budget.alignment(4000):
                assert not lock.locked()
                large_worker.start()
                assert large_admitted.wait(5)
                assert not large_running.is_set()
            assert not large_running.is_set()

        assert large_running.wait(5)
        small_worker.start()
        assert small_waiting.wait(5)
        assert not small_running.is_set()
        let_large_finish.set()
        assert small_running.wait(5)
    finally:
        let_large_finish.set()
        if large_worker.ident is not None:
            large_worker.join(timeout=5)
        if small_worker.ident is not None:
            small_worker.join(timeout=5)
