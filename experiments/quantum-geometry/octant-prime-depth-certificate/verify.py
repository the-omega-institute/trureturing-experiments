"""Combine all octant replay shards and check the finite prime range."""

import argparse
from math import isqrt
from pathlib import Path


def primes_below(limit):
    composite = bytearray(limit)
    for p in range(2, isqrt(limit - 1) + 1):
        if not composite[p]:
            start = p * p
            composite[start:limit:p] = b"\1" * ((limit - 1 - start) // p + 1)
    return [p for p in range(2, limit) if not composite[p]]


def canonical_prefix_count(depth_cap):
    counts = [1, 0, 0, 0]
    for _ in range(min(4, depth_cap - 1)):
        extended = [count * (labels + 1) for labels, count in enumerate(counts)]
        for labels in range(3):
            extended[labels + 1] += counts[labels]
        counts = extended
    return sum(counts)


def combine(limit, depth_cap, shards, prime_count, paths):
    payload_size = (prime_count + 7) // 8
    prefixes = canonical_prefix_count(depth_cap)
    seen = set()
    combined = 0
    for path in paths:
        with path.open("rb") as stream:
            if stream.readline() != b"octant-prime-depth-v1\n":
                raise ValueError(f"{path} has an unknown replay format")
            header = list(map(int, stream.readline().split()))
            payload = stream.read(payload_size + 1)
        if len(header) != 7 or header[:3] != [limit, depth_cap, shards]:
            raise ValueError(f"{path} has incompatible replay parameters")
        index, count, found_prefixes, assigned = header[3:]
        if not 0 <= index < shards or index in seen:
            raise ValueError(f"{path} has an invalid or duplicate shard index")
        if count != prime_count or len(payload) != payload_size:
            raise ValueError(f"{path} has a mismatched prime count or payload size")
        if found_prefixes != prefixes or assigned != len(range(index, prefixes, shards)):
            raise ValueError(f"{path} has an incorrect prefix count")
        bits = int.from_bytes(payload, "little")
        if bits.bit_length() > prime_count:
            raise ValueError(f"{path} has nonzero padding")
        seen.add(index)
        combined |= bits
    if len(seen) != shards:
        raise ValueError(f"missing shard indices {sorted(set(range(shards)) - seen)}")
    return combined.to_bytes(payload_size, "little")


def contains(bits, index):
    return bool(bits[index // 8] & (1 << (index % 8)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prime_limit_exclusive", type=int)
    parser.add_argument("depth_cap", type=int)
    parser.add_argument("shards", type=int)
    parser.add_argument("files", type=Path, nargs="+")
    args = parser.parse_args()
    limit, depth_cap, shards = args.prime_limit_exclusive, args.depth_cap, args.shards
    if not (3 <= limit <= 56_189_340 and 1 <= depth_cap <= 17 and 1 <= shards <= 32):
        parser.error("prime limit, depth cap or shard count is out of range")
    primes = primes_below(limit)
    try:
        bits = combine(limit, depth_cap, shards, len(primes), args.files)
    except (OSError, ValueError) as error:
        parser.exit(2, f"{error}\n")
    covered = sum(byte.bit_count() for byte in bits)
    print(f"Prime limit (exclusive) {limit}, depth cap {depth_cap}, {shards} shards")
    print(f"{covered:,} of {len(primes):,} primes covered by their deadlines")
    if covered != len(primes):
        first = next(p for i, p in enumerate(primes) if not contains(bits, i))
        print(f"First uncovered prime {first}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
