from contextlib import contextmanager
from types import SimpleNamespace
from weakref import WeakSet

import pytest

from ATARVA import consensus, realignment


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
