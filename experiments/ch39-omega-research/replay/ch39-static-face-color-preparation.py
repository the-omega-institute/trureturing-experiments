"""单环、全部静态三角环及四边环的十五态实作用选出的共同色制备。"""
from collections import Counter
from itertools import combinations, pairwise, permutations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq

root = Path(__file__).resolve().parent
mixed = run_path(str(root/"ch39-mixed-color-windings.py"))
shell = run_path(str(root/"ch39-shell-shortest-flux.py"))


def cycle_products(length):
    # 限简单环。最小编号作起点，两个方向只记编号次序较小者。
    for start, *rest in combinations(range(19), length):
        for order in permutations(rest):
            if order[0] > order[-1]:
                continue
            cycle = (start, *order, start)
            if any(tuple(sorted(edge)) not in shell["edges"] for edge in pairwise(cycle)):
                continue
            yield shell["walk_product"](cycle)


def static_harmonics(length):
    phases = Counter((u, abs(v)) for u, v, clock in cycle_products(length)
                     if not any(clock.values()))
    assert phases.total() == {3: 433, 4: 3780}[length]
    means = [arb(0)]*12
    for (u, v), count in phases.items():
        x = arb(u)/arb(u*u+3*v*v).sqrt()
        cosines = [arb(1), x]
        for _ in range(2, 12):
            cosines.append(2*x*cosines[-1]-cosines[-2])
        for j, c in enumerate(cosines):
            means[j] += count*c/phases.total()
    return means


def verify():
    ctx.prec = 320
    rows, vertices = mixed["sharp"]["admissible_vertices"]()
    winner = tuple(fmpq(n, 28600) for n in (2902, 0, 1060, 17553, 4463, 2610, 0, 12))
    assert winner in vertices
    for length, c in (("单环", mixed["harmonics"]([1])), (3, static_harmonics(3)),
                      (4, static_harmonics(4))):
        def value(row):
            return 2*c[3]+c[6]+sum(mixed["colored"](c, 1, k) for k in row)
        forward = [value(r) for r in rows]
        reverse = [value(tuple(-k for k in r)) for r in rows]
        assert all(a != b if isinstance(a, fmpq) else not a.overlaps(b)
                   for a, b in zip(forward, reverse))
        assert all(forward[i] > reverse[i] for i, w in enumerate(winner) if w)
        best = [max(a,b) for a,b in zip(forward, reverse)]
        scores = [sum(z*p for z,p in zip(best, v)) for v in vertices]
        gap = scores[vertices.index(winner)]-max(x for v, x in zip(vertices, scores) if v != winner)
        assert gap > 0
        print("环族与最优顶点相对其他无向顶点的最小均值差", length, arb(gap).str(13))

    adj = mixed["sharp"]["adjacent"]
    active = [(r, p) for r, p in zip(rows, winner) if p]
    for shift in (-1, 0, 1):
        ns = tuple(n+shift for n in adj["three"]["NUMBERS"])
        raw = adj["forward"](ns, [(r,) for r, p in active])
        readings = [(*g, h[0]+t[0], h[1]+t[1]) for g, h, t in raw]
        out = [sum(arb(p)*x for (_, p), x in zip(active, col)) for col in zip(*readings)]
        if shift < 0:
            assert out[0] > 0 and all(x < 0 for x in out[1:])
        else:
            assert out[0] < 0 < out[1] and out[2] > 0 > out[3]
        print("编号位移、两谱曲率和两谱电磁", shift, *(x.str(13) for x in out))


if __name__ == "__main__":
    verify()
