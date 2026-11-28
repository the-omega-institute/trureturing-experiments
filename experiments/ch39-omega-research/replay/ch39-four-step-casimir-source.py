"""极点四步有理质量源的最短性与逐闭路绝对误差放大率。"""
from collections import defaultdict
from fractions import Fraction
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import fmpq, fmpq_mat, fmpz

shell = run_path(str(Path(__file__).with_name("ch39-shell-shortest-flux.py")))
POLE = shell["POLE"]
CHOSEN = ((14, 0, 7, 5, 14), (14, 0, 8, 1, 14), (14, 9, 12, 17, 14),
          (14, 9, 7, 17, 14), (14, 9, 18, 10, 14))


def short_loops():
    partial = [(POLE,)]
    for depth in range(1, 4):
        partial = [(*path, site) for path in partial for site in range(19)
                   if site != POLE and tuple(sorted((path[-1], site))) in shell["edges"]
                   and (len(path) == 1 or site != path[-2])]
        if depth >= 2:
            for path in partial:
                yield (*path, POLE)


def static_columns():
    groups = defaultdict(dict)
    for path in short_loops():
        a, b, clocks = shell["walk_product"](path)
        if any(clocks.values()):
            continue
        norm = a*a + 3*b*b
        squarefree = 1
        for prime, exponent in fmpz(norm).factor():
            if exponent % 2:
                squarefree *= int(prime)
        t = Fraction(a, squarefree * isqrt(norm // squarefree))
        x2 = squarefree * t*t  # cos θ=t√squarefree
        if x2 == 1 and t > 0:
            continue
        if len(path) == 4:
            assert squarefree != 1 and t != 0
        # 五场按绝对荷 1,4,2,3,6 排列。唯有 q=1,3 含单个根式。
        rational = (2, 2-2*(8*x2*x2-8*x2+1), 4*(1-x2),
                    2, 2-2*(32*x2**3-48*x2*x2+18*x2-1))
        radical = (-2*t, -2*(4*x2-3)*t)
        groups[squarefree].setdefault(t, (path, rational, radical))
    return groups


def exact_row(entries):
    return [fmpq(x.numerator, x.denominator) for x in entries]


def determinant2(a, b):
    return a[0]*b[1] - a[1]*b[0]


def verify():
    groups = static_columns()
    assert sum(map(len, groups.values())) == 202 and len(groups[1]) == 13
    cost_one = []
    paths_to_rows = {}
    for path, col, radical in groups.pop(1).values():
        values = list(col)
        values[0] += radical[0]
        values[3] += radical[1]
        row = exact_row(values)
        paths_to_rows[path] = row
        cost_one.append(row)
    for group in groups.values():
        rows = list(group.values())
        roots = [r for _, _, r in rows]
        if len(rows) == 1:
            assert roots[0][0] != 0
            continue
        if len(rows) == 2:
            assert determinant2(*roots) != 0
            continue
        assert len(rows) == 3
        a, b, c = roots
        weights = [determinant2(b, c), determinant2(c, a), determinant2(a, b)]
        norm = sum(map(abs, weights))
        assert norm > 0
        weights = [w / norm for w in weights]
        assert all(sum(w * r[k] for w, r in zip(weights, roots)) == 0 for k in range(2))
        cost_one.append(exact_row(sum(w * col[k] for w, (_, col, _) in zip(weights, rows))
                                  for k in range(5)))
    assert len(cost_one) == 15
    basis = fmpq_mat([paths_to_rows[p] for p in CHOSEN])
    target = fmpq_mat([[-fmpq(1, 2)], [fmpq(1, 3)], [-fmpq(1, 3)], [fmpq(1, 2)], [2]])
    w = basis.transpose().solve(target)
    assert basis.transpose()*w == target
    cost = sum(abs(x) for x in w.entries())
    dual = basis.solve(fmpq_mat([[1 if x > 0 else -1] for x in w.entries()]))
    assert all(abs((fmpq_mat([col])*dual)[0, 0]) <= 1 for col in cost_one)
    assert (target.transpose()*dual)[0, 0] == cost
    assert 63852475642750 < cost < 63852475642751
    # 五条有限阶路径的已知权给出另一种读数误差预算。
    finite = run_path(str(Path(__file__).with_name("ch39-shell-casimir-mass-source.py")))
    assert sum(map(abs, finite["SOURCE"].values())) == Fraction(23, 24)
    print("四步最优总绝对权", float(cost), "有限阶五路的总绝对权", Fraction(23, 24))


if __name__ == "__main__":
    verify()
