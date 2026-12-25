"""length_range replaces np.percentile for short lists of allele lengths and must give the same rounded values."""
import random

import numpy as np
import pytest

from ATARVA.sub_operation_utils import length_range


def expected_range(lengths):
    return [round(x) for x in np.percentile(np.array(lengths), [2.5, 97.5])]


def test_matches_numpy_for_every_length_up_to_200():
    rng = random.Random(7)
    for size in range(1, 201):
        for spread in (0, 1, 3, 60, 20_000):
            for _ in range(5):
                lengths = [rng.randint(0, spread) + 11 for _ in range(size)]
                before  = list(lengths)
                assert length_range(lengths) == expected_range(lengths), lengths
                assert lengths == before        # the caller's list keeps its order


@pytest.mark.parametrize('size', [2, 21, 41, 61, 101])
def test_exact_halves_round_like_numpy(size):
    """Positions that fall on or near the middle of two neighbours, e.g. 21 reads: 0.025 * 20 = 0.5."""
    for low in range(0, 12):
        for step in (1, 2, 3, 5):
            lengths = [low + step * i for i in range(size)]
            assert length_range(lengths) == expected_range(lengths), lengths


def test_empty_list_is_an_error():
    with pytest.raises(IndexError):
        length_range([])
