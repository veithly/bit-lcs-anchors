"""Bit-parallel longest common subsequences with original-position witnesses."""
from __future__ import annotations

from collections.abc import Hashable, Iterable
from typing import TypeVar

T = TypeVar("T", bound=Hashable)
Pair = tuple[int, int]

__all__ = ["length", "alignment", "indel_distance", "verify"]


def _row(a: tuple[T, ...], b: tuple[T, ...]) -> int:
    """Bit j is the increase in LCS length when appending b[j] to b[:j]."""
    if not (a and b):
        return 0
    width = (len(b) + 7) // 8
    data: dict[T, bytearray] = {}
    for j, token in enumerate(b):
        if token not in data:
            data[token] = bytearray(width)
        data[token][j // 8] |= 1 << (j % 8)
    masks = {t: int.from_bytes(bits, "little") for t, bits in data.items()}
    del data
    row = 0
    for t in a:
        x = row | masks.get(t, 0)
        row = x & ~(x - ((row << 1) | 1))
    return row


def _length(a: tuple[T, ...], b: tuple[T, ...]) -> int:
    if len(a) < len(b):
        a, b = b, a
    return _row(a, b).bit_count()


def length(left: Iterable[T], right: Iterable[T]) -> int:
    """Return the length of a longest common subsequence."""
    return _length(tuple(left), tuple(right))


def indel_distance(left: Iterable[T], right: Iterable[T]) -> int:
    """Minimum insertions plus deletions. A replacement costs two."""
    a, b = tuple(left), tuple(right)
    return len(a) + len(b) - 2 * _length(a, b)


def _prefix(a: tuple[T, ...], b: tuple[T, ...]) -> list[int]:
    bits = _row(a, b).to_bytes((len(b) + 7) // 8, "little")
    result = [0]
    for j in range(len(b)):
        result.append(result[-1] + ((bits[j // 8] >> (j % 8)) & 1))
    return result


def _split(a: tuple[T, ...], b: tuple[T, ...], cut: int) -> int:
    front = _prefix(a[:cut], b)
    back = _prefix(a[cut:][::-1], b[::-1])
    return max(range(len(b) + 1), key=lambda j: front[j] + back[len(b) - j])


def alignment(left: Iterable[T], right: Iterable[T]) -> tuple[Pair, ...]:
    """Return a deterministic optimal tuple of increasing zero-based index pairs."""
    a, b = tuple(left), tuple(right)
    flip = len(a) < len(b)
    if flip:
        a, b = b, a
    pairs: list[Pair] = []

    def visit(i: int, end_i: int, j: int, end_j: int) -> None:
        if i == end_i or j == end_j:
            return
        if end_i - i == 1 or end_j - j == 1:
            for u in range(i, end_i):
                for v in range(j, end_j):
                    if a[u] == b[v]:
                        pairs.append((v, u) if flip else (u, v))
                        return
            return
        mid = (i + end_i) // 2
        split = j + _split(a[i:end_i], b[j:end_j], mid - i)
        visit(i, mid, j, split)
        visit(mid, end_i, split, end_j)

    visit(0, len(a), 0, len(b))
    return tuple(pairs)


def verify(left: Iterable[T], right: Iterable[T], pairs: Iterable[Pair]) -> bool:
    """Check positions, labels and optimality. Other optimal alignments are valid."""
    a, b = tuple(left), tuple(right)
    i = j = -1
    count = 0
    for p in pairs:
        if not isinstance(p, (tuple, list)) or len(p) != 2:
            return False
        u, v = p
        if type(u) is not int or type(v) is not int:
            return False
        if not (i < u < len(a) and j < v < len(b) and a[u] == b[v]):
            return False
        i, j = u, v
        count += 1
    return count == _length(a, b)
