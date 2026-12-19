"""Compare sharded results against the unreduced tree through depth eight."""

from math import isqrt
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from verify import combine, contains


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def children(a, b, c):
    ab, bc, ca = add(a, b), add(b, c), add(c, a)
    return (a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)


def norms_through(depth_cap):
    level = [((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    depth_norms = []
    for depth in range(depth_cap + 1):
        norms = {sum(x * x for x in vertex) for cell in level for vertex in cell}
        if depth:
            assert depth_norms[-1] <= norms
        assert max(norms) == (4**depth + 2) // 3
        depth_norms.append(norms)
        if depth < depth_cap:
            level = [child for cell in level for child in children(*cell)]
    assert depth_norms[3] == {1, 2, 5, 6, 10, 13, 14, 18, 21, 22}
    return depth_norms


def check(replay, folder, depth_cap, limit, shards):
    primes = [
        n for n in range(2, limit)
        if all(n % d for d in range(2, isqrt(n) + 1))
    ]
    norms = norms_through(depth_cap)
    paths = [folder / f"depth-{depth_cap}-shard-{i}.bits" for i in range(shards)]
    for index, path in enumerate(paths):
        subprocess.run(
            [replay, str(limit), str(depth_cap), str(shards), str(index), str(path)],
            check=True, stdout=subprocess.DEVNULL,
        )

    bits = combine(limit, depth_cap, shards, len(primes), paths)
    for index, p in enumerate(primes):
        bound = next(d for d in range(16) if p <= (4**d + 2) // 3)
        check_depth = min(bound + 4, depth_cap)
        expected = any(norm % p == 0 for norm in norms[check_depth])
        assert contains(bits, index) == expected, (index, p, check_depth)

    for invalid_paths in (paths[:-1], [paths[0], *paths[:-1]]):
        try:
            combine(limit, depth_cap, shards, len(primes), invalid_paths)
        except ValueError:
            pass
        else:
            raise AssertionError("accepted an incomplete or duplicate shard set")
    print(f"Depth {depth_cap}, {len(primes)} primes, {shards} shards match the unreduced tree")


def main():
    replay, = sys.argv[1:]
    with TemporaryDirectory() as folder:
        check(replay, Path(folder), depth_cap=5, limit=400, shards=16)
        check(replay, Path(folder), depth_cap=8, limit=5000, shards=16)


if __name__ == "__main__":
    main()
