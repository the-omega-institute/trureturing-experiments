#!/usr/bin/env python3
"""Compare both full replays, including exact outward decimal endpoints."""
import argparse
import json
from collections import Counter
from pathlib import Path

from flint import arb, ctx, fmpq

ctx.prec = 384


def endpoints(ball):
    midpoint, radius, exponent = map(int, ball["arb"])
    assert radius >= 0
    scale = fmpq(10)**exponent
    return (midpoint-radius)*scale, (midpoint+radius)*scale


def as_ball(ball):
    midpoint, radius, exponent = map(int, ball["arb"])
    return arb(midpoint, radius)*arb(10)**exponent


def compare(left, right, path, counts):
    if isinstance(left, dict) and set(left) == {"arb"}:
        assert isinstance(right, dict) and set(right) == {"arb"}, path
        a, b = endpoints(left)
        c, d = endpoints(right)
        assert a <= d and c <= b and as_ball(left).overlaps(as_ball(right)), (path, left, right)
        counts["overlapping Arb balls"] += 1
        counts[f"balls in {path.split('.')[0]}"] += 1
    elif isinstance(left, dict):
        assert isinstance(right, dict) and left.keys() == right.keys(), path
        for key in left:
            compare(left[key], right[key], f"{path}.{key}" if path else key, counts)
    elif isinstance(left, list):
        assert isinstance(right, list) and len(left) == len(right), path
        for index, (a, b) in enumerate(zip(left, right)):
            subpath = f"{path}.{index}"
            compare(a, b, subpath, counts)
    else:
        assert type(left) is type(right) and left == right, (path, left, right)
        if type(left) is int:
            counts["identical integers"] += 1
        elif type(left) is bool:
            counts["identical booleans"] += 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("standard", type=Path)
    parser.add_argument("crosscheck", type=Path)
    args = parser.parse_args()
    a, b = (json.loads(p.read_text()) for p in (args.standard, args.crosscheck))
    assert a.keys() == {"shared","heights","A","B","C1","C2","D1","D2"}
    counts = Counter()
    compare(a,b,"",counts)
    print(json.dumps(dict(counts), indent=2))
    print("100% Arb ball overlap and 100% integer identity")


if __name__ == "__main__":
    main()
