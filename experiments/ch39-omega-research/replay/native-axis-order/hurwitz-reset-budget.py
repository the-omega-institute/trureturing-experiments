"""Exact optimal parity discrimination with repeated first-failure runs on one height."""

from fractions import Fraction
from functools import cache
from math import comb


def strict_chains(k, previous=0):
    yield ()
    for required in range(previous + 1, 1 << k):
        if previous & required == previous:
            for tail in strict_chains(k, required):
                yield (required, *tail)


def transcript_partitions(k):
    """All ordered group requirements, including a voluntary end at any prefix."""
    partitions = set()
    for chain in strict_chains(k):
        cells = [0] * (len(chain) + 1)
        for world in range(1 << k):
            stop = next((j for j, req in enumerate(chain) if world & req != req), len(chain))
            cells[stop] |= 1 << world
        partitions.add(tuple(sorted(cell for cell in cells if cell)))
    return partitions


def adaptive_optima(k):
    partitions = transcript_partitions(k)
    total = 1 << k
    evens = sum(1 << world for world in range(total) if world.bit_count() % 2 == 0)
    odds = ((1 << total) - 1) ^ evens

    @cache
    def advantage(worlds, runs):
        plus = (worlds & evens).bit_count()
        minus = (worlds & odds).bit_count()
        if not runs or not plus or not minus:
            return abs(plus - minus)
        # Every observed cell can select its own next experiment after restoration.
        return max(sum(advantage(cell & worlds, runs - 1) for cell in cut if cell & worlds)
                   for cut in partitions)

    return [Fraction(advantage((1 << total) - 1, m), total) for m in range(k + 1)]


def scan_mass(k, runs):
    """Enumerate first missing positions, restoring the same subset between runs."""
    counts = {}
    for world in range(1 << k):
        cursor = 0
        stops = []
        for _ in range(runs):
            while cursor < k and world & (1 << cursor):
                cursor += 1
            stops.append(cursor)
            if cursor == k:
                break
            cursor += 1
        key = tuple(stops)
        counts[key] = counts.get(key, 0) + (-1) ** world.bit_count()
    return Fraction(sum(abs(count) for count in counts.values()), 1 << k)


def exact(k, runs):
    return Fraction(sum(comb(k - 1, j) for j in range(min(runs, k))), 1 << (k - 1))


if __name__ == '__main__':
    for k in range(1, 5):
        assert adaptive_optima(k) == [exact(k, m) for m in range(k + 1)]
    for k in range(1, 13):
        for m in range(k + 2):
            assert scan_mass(k, m) == exact(k, m)
    print('All adaptive chains for k = 1..4. Scalar scan for k = 1..12.')
    print('k = 6, one through six runs:', ', '.join(str(exact(6, m)) for m in range(1, 7)))
