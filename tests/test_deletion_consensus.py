from unittest.mock import Mock

import pytest

from ATARVA import sub_operation_utils as ops


@pytest.mark.parametrize('seqs', [[''] * 41 + ['AC' * 5], ['', '', 'AC'], ['', '']])
def test_deletion_majority_skips_poa(monkeypatch, seqs):
    def unexpected_poa(*args, **kwargs):
        pytest.fail('Deletion consensus should bypass abPOA')

    monkeypatch.setattr(ops, 'consensus_seq_poa', unexpected_poa)
    reads = {i: (seq,) for i, seq in enumerate(seqs)}
    assert ops.alt_sequence(reads, reads, False, {}) == ['<DEL>', 0]


@pytest.mark.parametrize('deleted', [0, 1, 2])
def test_nonempty_majority_or_tie_keeps_read_names(monkeypatch, deleted):
    def check_poa(seqs, amplicon, aligners, **kwargs):
        assert seqs == ['AC', 'AC']
        assert kwargs['read_names'] == ['a', 'b']
        return 'AC'

    monkeypatch.setattr(ops, 'consensus_seq_poa', check_poa)
    reads = [('AC',), ('AC',), ('',), ('',)]
    assert ops.alt_sequence(reads, range(2 + deleted), False, {}, logger=Mock(),
                            read_names=['a', 'b', 'c', 'd']) == ['AC', 2]


def test_deletion_vote_is_local_to_each_cluster():
    reads = [('',), ('',), ('AC',), ('AC',), ('AC',)]
    assert ops.alt_sequence(reads, [0, 1, 2], False, {}) == ['<DEL>', 0]
    assert ops.alt_sequence(reads, [3, 4], False, {}) == ['AC', 2]


@pytest.mark.parametrize('deleted, expected', [(59, ['AC', 2]), (60, ['<DEL>', 0])])
def test_deletion_threshold_is_inclusive(deleted, expected):
    reads = [('',)] * deleted + [('AC',)] * (100 - deleted)
    assert ops.alt_sequence(reads, range(100), False, {}) == expected
