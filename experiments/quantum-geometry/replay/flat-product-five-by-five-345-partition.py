"""Audit the exact closed partitions using the canonical replay's predicates.

Adapted from the R101 spectral-190068-canonical worker's audit-cover.py.
"""
import hashlib
import json
from math import prod
from pathlib import Path

def partition(grid, leaves, internal=None, depths=None):
    root = (0, grid//4, 0, grid//2, 0, grid)
    terminal = set(leaves)
    splits = set()
    pending = [(root, 0)]
    max_depth = 0
    while pending:
        box, depth = pending.pop()
        max_depth = max(max_depth, depth)
        if box in terminal:
            terminal.remove(box)
            if depths is not None:
                assert depth == depths[box]
            continue
        if internal is not None:
            assert box in internal
        assert box not in splits
        splits.add(box)
        sl, sh, tl, th, rl, rh = box
        _, axis = max(((3*(sh-sl), 0), (2*(th-tl), 2), (2*(rh-rl), 4)))
        lo, hi = box[axis:axis+2]
        mid = (lo+hi)//2
        assert lo < mid < hi
        pending.append((box[:axis] + (lo, mid) + box[axis+2:], depth+1))
        pending.append((box[:axis] + (mid, hi) + box[axis+2:], depth+1))
    assert not terminal and len(splits)+1 == len(leaves)
    if internal is not None:
        assert splits == internal
    volume = sum(prod(hi-lo for lo, hi in zip(box[::2], box[1::2])) for box in leaves)
    assert volume == grid**3//8
    canonical = sorted((*box, reason) for box, reason in leaves.items())
    digest = hashlib.sha256(json.dumps(canonical, separators=(",", ":")).encode()).hexdigest()
    print(f"PASS root={root} exact partition volume={volume} leaves={len(leaves)} "
          f"splits={len(splits)} max_depth={max_depth} sorted (box,reason) sha256={digest}")


def interval_partition(lo, hi, cells):
    cursor = lo
    for left, right in sorted(cells):
        assert left == cursor and left <= right
        cursor = right
    assert cursor == hi
    if hi == lo:
        assert cells == [(lo, hi)]
