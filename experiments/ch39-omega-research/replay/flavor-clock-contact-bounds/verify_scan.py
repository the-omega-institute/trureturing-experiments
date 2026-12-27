"""Recompute every block in a four-reading contact scan receipt."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from continue_scan import block
from flint import arb


def verify_scan(path, workers):
    with path.open() as receipt:
        expected = json.load(receipt)
    counts = sorted(expected["counts"])
    if not counts or any(a[0] + a[1] != b[0] for a, b in zip(counts, counts[1:])):
        raise ValueError(f"{path}: scan blocks must be contiguous")
    center = int(path.stem.removeprefix("scan-"))
    if not counts[0][0] <= center < counts[-1][0] + counts[-1][1]:
        raise ValueError(f"{path}: scan does not span its contact")
    expected_hits = expected["hits"]
    if not any(int(n) <= center for n in expected_hits) or not any(
        int(n) > center for n in expected_hits
    ):
        raise ValueError(f"{path}: accepted hits do not bracket the contact")
    starts = [row[0] for row in counts]
    sizes = [row[1] for row in counts]
    hits = {}
    with ProcessPoolExecutor(max_workers=workers) as executor:
        for row, (actual, block_hits) in zip(counts, executor.map(block, starts, sizes)):
            if actual != row:
                raise ValueError(f"{path}: expected {row}, got {actual}")
            hits.update({str(n): values for n, values in block_hits.items()})
    if hits.keys() != expected_hits.keys():
        raise ValueError(f"{path}: accepted indices differ")
    for index, values in hits.items():
        if not all(arb(a).overlaps(arb(b)) for a, b in zip(values, expected_hits[index], strict=True)):
            raise ValueError(f"{path}: accepted readings disagree at {index}")
    print(f"PASS {path.name}: {len(counts)} contiguous blocks, {sum(sizes)} zeros, {len(hits)} hits")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipts", type=Path, nargs="+")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    for path in args.receipts:
        verify_scan(path, args.workers)
