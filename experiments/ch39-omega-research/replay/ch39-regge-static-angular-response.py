"""体对角静态源的有限格方向差与长波牛顿核的四阶修正。"""
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import arb, arb_mat, ctx

def verify():
    coeff = run_path(str(Path(__file__).with_name("ch39-regge-fierz-pauli.py")))["coefficients"]()
    x, y, z = sp.symbols("x y z")
    d = sp.Matrix([x, y, z, -x-y-z])
    D = d.dot(d)
    H0, H2, H4 = (sp.zeros(15) for _ in range(3))
    for (a, b, delta), weight in coeff.items():
        phase = d.dot(delta)
        H0[a, b] += sp.Rational(weight, 240)
        H2[a, b] -= sp.Rational(weight, 1920) * phase**2
        H4[a, b] += sp.Rational(weight, 92160) * phase**4

    source = sp.zeros(15, 1)
    source[14] = sp.Rational(5, 4)
    sizes = [mask.bit_count() for mask in range(1, 16)]
    v = sp.Matrix([10*n - 3*n*n for n in sizes])
    assert H0*v == sp.zeros(15, 1) and (source.T*v)[0] == -10
    r = D*source - H2*v
    nullspace = sp.Matrix.hstack(*H0.nullspace())
    assert (nullspace.T*r).applyfunc(sp.expand) == sp.zeros(10, 1)
    indices = [0, 1, 2, 3, 7]
    s = r[indices, :]
    numerator = (v.T*H4*v - s.T*H0[indices, indices].inv()*s)[0]
    assert sp.expand(numerator - sp.Rational(83, 240)*D**2
                     - sum(p**4 for p in d)/6) == 0

    # 单位静态方向的驻值至多有三种分量。三个不同值时重复分量为零。
    ratios = []
    for k in (1,2,3):
        vec = [4-k]*k+[-k]*(4-k)
        ratios.append(sp.Rational(sum(t**4 for t in vec),sum(t*t for t in vec)**2))
    ratios.append(sp.Rational(1,2))
    bounds = [sp.Rational(83,240)+f/6 for f in (min(ratios),max(ratios))]
    assert bounds==[sp.Rational(31,80),sp.Rational(319,720)]
    print("全体静态方向的有限项两端与差",*bounds,bounds[1]-bounds[0])

    ctx.prec = 192
    kept = [mask-1 for mask in range(1, 16) if mask.bit_count() != 1]
    index = {a: i for i, a in enumerate(kept)}

    def response(direction):
        matrix = arb_mat(11, 11)
        for (a, b, delta), weight in coeff.items():
            if a in index and b in index:
                phase = sum(k*s for k, s in zip(direction, delta))
                matrix[index[a], index[b]] += weight*(arb.pi()*phase/48).cos()
        rhs = arb_mat(11, 1)
        rhs[index[14], 0] = arb(5)/4
        return (-240*rhs.transpose()*matrix.solve(rhs))[0, 0]

    difference = response((7, 1, -1, -7)) - response((5, 5, -5, -5))
    assert arb("0.04643391207198") < difference < arb("0.04643391207200")
    print(difference.str(17))


if __name__=="__main__":
    verify()
