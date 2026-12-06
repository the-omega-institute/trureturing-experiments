"""Exact recovery scores under a finite classical Walsh error record."""

from collections.abc import Iterator
from fractions import Fraction

DIMENSION = 8


def partitions(size: int) -> Iterator[tuple[tuple[int, ...], ...]]:
    """Enumerate set partitions once, ordered by the first member of each block."""
    if size == 0:
        yield ()
        return
    last = size - 1
    for previous in partitions(last):
        for index, block in enumerate(previous):
            yield previous[:index] + (block + (last,),) + previous[index + 1:]
        yield previous + ((last,),)


def fidelity(error: int, correction: int) -> Fraction:
    """Entangled-reference overlap after a Walsh error and correction."""
    trace = sum((-1) ** (((error ^ correction) & x).bit_count() % 2) for x in range(DIMENSION))
    return Fraction(trace**2, DIMENSION**2)


def replay(eta: Fraction) -> list[Fraction]:
    weights = (1 - 7 * eta / 8,) + (eta / 8,) * 7
    overlaps = tuple(tuple(fidelity(error, correction) for correction in range(DIMENSION))
                     for error in range(DIMENSION))
    best = [Fraction(0)] * (DIMENSION + 1)
    tested = 0
    for partition in partitions(DIMENSION):
        score = sum(max(sum(weights[error] * overlaps[error][correction] for error in block)
                        for correction in range(DIMENSION))
                    for block in partition)
        best[len(partition)] = max(best[len(partition)], score)
        tested += 1
    assert tested == 4140
    assert best[1:] == [1 - (DIMENSION - messages) * eta / DIMENSION
                        for messages in range(1, DIMENSION + 1)]
    return best[1:]


if __name__ == "__main__":
    print("eta: fidelity with 1, ..., 8 record values")
    for eta in map(Fraction, ("0", "1/3", "4/7", "1")):
        print(f"{eta}: {', '.join(map(str, replay(eta)))}")
