"""在含对角点的完整非负整数壳中，检验三条频带记录所需的最小点数。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

prior = run_path(str(Path(__file__).with_name("ch39-prime-support-selects-shell.py")))


def matches(u, cutoff):
    radius = 3*u*u
    points = prior["lattice"]["shell"](radius)
    if len(points)>cutoff:
        return len(points), []
    distances = sorted({0} | {sum((a-b)**2 for a,b in zip(p,q)) for p,q in combinations(points,2)})
    theta = {d:(1-arb(d)/(2*radius)).acos() for d in distances}
    rows = []
    for j,origin in enumerate(distances):
        available = distances[j+1:]
        first = [d for d in available if prior["inside"](theta[d]-theta[origin],8,27)]
        second = [d for d in available if prior["inside"](theta[d]-theta[origin],7,27)
                  and not prior["inside"](theta[d]-theta[origin],6,16)]
        rows.extend((origin,a,b) for a in first for b in second if a<b)
    return len(points),rows


if __name__ == "__main__":
    ctx.prec = 192
    groups = []
    for u in range(1,26,2):
        n, triples = matches(u,25)
        assert n >= u
        if triples:
            groups.append((n,u,triples))
    assert [(n,u,len(v)) for n,u,v in sorted(groups)] == [(19,17,1),(25,23,3)]
    for n,u,rows in sorted(groups):
        print("点数、奇对角参数、全部弦长三元组",n,u,rows)
