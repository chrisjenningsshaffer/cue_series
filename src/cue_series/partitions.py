"""Integer partitions: counting, enumeration and the rank and crank statistics.

A partition is a tuple of positive integers in weakly decreasing order.
"""

from __future__ import annotations

from collections.abc import Iterator

from flint import fmpz

from .products import etaq
from .series import QSeries

__all__ = [
    "partition_count",
    "partition_series",
    "partitions",
    "conjugate",
    "rank",
    "crank",
]

Partition = tuple[int, ...]


def partition_count(n: int) -> int:
    """The number p(n) of partitions of n (0 for negative n)."""
    if n < 0:
        return 0
    return int(fmpz(n).partitions_p())


def partition_series(prec: int) -> QSeries:
    """The generating function ``sum p(n) q^n = 1 / (q; q)_oo``."""
    return etaq(1, prec=prec).inverse()


def partitions(n: int, max_part: int | None = None) -> Iterator[Partition]:
    """Generate the partitions of n, largest first part first.

    ``max_part`` restricts to partitions with every part at most ``max_part``.

    >>> list(partitions(4))
    [(4,), (3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)]
    """
    if n < 0:
        return
    if max_part is None or max_part > n:
        max_part = n
    if n == 0:
        yield ()
        return
    for first in range(max_part, 0, -1):
        for rest in partitions(n - first, first):
            yield (first, *rest)


def conjugate(partition: Partition) -> Partition:
    """The conjugate partition (transpose of the Ferrers diagram)."""
    if not partition:
        return ()
    return tuple(
        sum(1 for part in partition if part >= i) for i in range(1, partition[0] + 1)
    )


def rank(partition: Partition) -> int:
    """Dyson's rank: the largest part minus the number of parts."""
    if not partition:
        return 0
    return partition[0] - len(partition)


def crank(partition: Partition) -> int:
    """The Andrews-Garvan crank.

    With w the number of ones and m the number of parts larger than w, the
    crank is the largest part if w == 0, and m - w otherwise.
    """
    if not partition:
        return 0
    ones = partition.count(1)
    if ones == 0:
        return partition[0]
    return sum(1 for part in partition if part > ones) - ones
