"""求七个静态守恒原边源的完整 Regge 响应及两种极点留数。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

import sympy as sp

static = run_path(str(Path(__file__).with_name("ch39-regge-shear-contact-range.py")))


def verify():
    c, x, z = sp.symbols("c x z", real=True)
    masks = [m for m in range(1, 16) if (m & 1) == ((m >> 1) & 1)]
    assert masks == [3, 4, 7, 8, 11, 12, 15]
    keep = [mask for mask in range(1, 16) if mask not in (1, 2, 5, 9)]
    indices = [m-1 for m in keep]
    source_indices = [keep.index(m) for m in masks]
    h = static["static_hessian"](c).extract(indices, indices)
    response = -h.inv(method="DM").extract(source_indices, source_indices)
    response = response.applyfunc(lambda f: sp.cancel(f.subs(c**2, 1-x)))
    residue = response.applyfunc(lambda f: sp.cancel(x*f).subs(x, 0))
    b = sp.Matrix([4, 1, -6, 1, -6, -6, 1])
    massive = b*b.T/5
    assert (response-residue/x-massive/(25+x)).applyfunc(sp.cancel) == sp.zeros(7)
    poly = residue.charpoly().as_expr()
    lam = next(iter(poly.free_symbols))
    assert sp.expand(poly.subs(lam, z)-z*(z**2-5*z+5)**2*(5*z**2+2*z-35)/5) == 0
    assert residue.rank() == 6 and massive.rank() == 1
    assert sp.factor(response.det()) == -3125/(x**6*(x+25))
    assert all(residue[i, i] > 0 for i in range(7))
    assert min(residue.extract(ij, ij).det() for ij in combinations(range(7), 2)) == sp.Rational(3, 20)
    w = sp.Matrix([0, 3, 1, 3, 0, 0, 0])
    assert b.dot(w) == 0 and sp.cancel((w.T*response*w)[0]) == -3/x
    print("原边掩码", masks)
    print("零极点留数的十倍", 10*residue)
    print("质量极点留数为 bb^T/5，b =", list(b))
    print("零极点惯性（正、负、零）", 5, 1, 1, "三源纯负自响应", -3/x)


if __name__ == "__main__":
    verify()
