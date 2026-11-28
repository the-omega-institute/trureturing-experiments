"""排除把十九个单能级分给三份副本后，五项预解式同时具有磁平移对称。"""
from itertools import combinations
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb_mat, ctx

geo = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
PAIRS = tuple(combinations(range(3), 2))


def candidate_colors(prefix=(), last=(-1, -1, -1), switches=(0, 0, 0)):
    remaining = 19-len(prefix)
    deficits = [max(0, 10-x) for x in switches]
    if max(deficits) > remaining or sum(deficits) > 2*remaining:
        return
    if not remaining:
        yield prefix
        return
    # 首次出现的色依次编号，除去三个组整体换名的冗余。
    for color in range(min(2, max(prefix, default=-1)+1)+1):
        new_last, new_switches = list(last), list(switches)
        for k, pair in enumerate(PAIRS):
            if color in pair:
                new_switches[k] += int(last[k] >= 0 and last[k] != color)
                new_last[k] = color
        yield from candidate_colors(prefix+(color,), new_last, new_switches)


def has_full_rank(groups, gaps):
    a, b, c = groups
    columns = []
    for group, other in ((b, c), (c, b)):
        count = len(a)+len(group)-10
        assert count > 0
        values = [prod(gaps[i][j] for j in other) for i in a]
        for degree in range(count):
            columns.append([v*prod(gaps[i][j] for j in a[:degree]) for i, v in zip(a, values)])
    rank = len(columns)
    assert rank == len(a)-1
    for rows in combinations(range(len(a)), rank):
        minor = arb_mat([[col[k] for k in rows] for col in columns])
        if not minor.det().contains(0):
            return True
    return False


def verify(index):
    h = geo["matrix"](0, geo["phases"](acb.zeta_zero(index).imag))
    levels = sorted((z.real for z in h.eig(multiple=True)), key=float)
    assert all(x < y for x, y in zip(levels, levels[1:]))
    gaps = [[x-y for y in levels] for x in levels]
    count = 0
    for coloring in candidate_colors():
        groups = sorted(([i for i, c in enumerate(coloring) if c == k] for k in range(3)), key=len)
        assert has_full_rank(groups, gaps)
        count += 1
    assert count == 5984
    print("零点与排除的候选谱分组数", index, count)


if __name__ == "__main__":
    ctx.prec = 384
    for n in (2345698, 2346228):
        verify(n)
