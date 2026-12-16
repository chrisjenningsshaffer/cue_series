from collections import Counter

from cue_series import (
    conjugate,
    crank,
    partition_count,
    partition_series,
    partitions,
    rank,
)


def test_partition_count():
    assert [partition_count(n) for n in range(-1, 8)] == [0, 1, 1, 2, 3, 5, 7, 11, 15]
    assert partition_count(200) == 3972999029388


def test_series_matches_count():
    assert partition_series(60).coefficients() == [
        partition_count(n) for n in range(60)
    ]


def test_enumeration():
    assert list(partitions(4)) == [(4,), (3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)]
    assert list(partitions(0)) == [()]
    assert list(partitions(-1)) == []
    assert list(partitions(5, max_part=2)) == [(2, 2, 1), (2, 1, 1, 1), (1, 1, 1, 1, 1)]
    for n in range(20):
        assert sum(1 for _ in partitions(n)) == partition_count(n)


def test_conjugate():
    assert conjugate((4, 2, 1)) == (3, 2, 1, 1)
    assert conjugate(()) == ()
    assert all(conjugate(conjugate(p)) == p for p in partitions(12))
    assert all(rank(conjugate(p)) == -rank(p) for p in partitions(12))


def _is_equidistributed(statistic, n, modulus):
    counts = Counter(statistic(p) % modulus for p in partitions(n))
    return len(counts) == modulus and len(set(counts.values())) == 1


def test_rank_explains_the_congruences_mod_5_and_7():
    assert _is_equidistributed(rank, 9, 5)
    assert _is_equidistributed(rank, 14, 5)
    assert _is_equidistributed(rank, 12, 7)


def test_rank_fails_mod_11_but_crank_works():
    assert not _is_equidistributed(rank, 6, 11)
    assert _is_equidistributed(crank, 6, 11)
    assert _is_equidistributed(crank, 17, 11)
    assert _is_equidistributed(crank, 9, 5)
    assert _is_equidistributed(crank, 12, 7)
