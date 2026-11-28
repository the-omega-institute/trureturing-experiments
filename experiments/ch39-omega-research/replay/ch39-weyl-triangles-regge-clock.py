"""从真实三角环的整代外尔 Wilson 实迹恢复双钟，并读取既有铰链路由的三阶差。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_poly, arb, arb_mat, ctx
import sympy as sp

HERE = Path(__file__).resolve().parent
geo = run_path(str(HERE / "ch39-arc-relative-determinant.py"))
gravity = run_path(str(HERE / "ch39-complement-gravity-vertex.py"))
EDGES = {(i, j): (d, z) for i, j, d, z in geo["edges"]}


def character(x):
    return 32*x**6-24*x**4+8*x**3-1


def double(x):
    return 2*x*x-1


def derivative(x):
    return 192*x**5-96*x**3+24*x*x


def winding_count():
    c, d = sp.symbols("c d")
    assert sp.expand(sum(m*sp.chebyshevt(q, c) for m, q in ((6,1),(3,4),(3,2),(2,3),(1,6)))
                     -character(c)) == 0
    diffs = [sp.cancel((character(sp.chebyshevt(n,c))-character(sp.chebyshevt(n,d)))/(c-d))
             for n in (1, 2, 3)]
    polys = [sp.Poly(sp.resultant(diffs[0], f, d), c).sqf_part() for f in diffs[1:]]
    common = sp.gcd(*polys).monic().as_expr()
    assert sp.expand(common - c*(4*c*c+2*c-1)/4) == 0
    assert sp.rem(character(c), 4*c*c+2*c-1, c) == 5*c-sp.Rational(5, 2)
    assert character(0) == -1 and 4*sp.Rational(3,10)**2+2*sp.Rational(3,10)-1 != 0
    # 两次绕行确有异余弦同读数解，以严格收缩盒见证。
    center = [arb(v).mid() for v in ("-0.87166969704403672436","-0.73315774601653745811")]
    r = arb("1e-13")
    box = [v+arb(0, r) for v in center]
    def jacobian(x, y):
        return arb_mat([[derivative(x), -derivative(y)],
                        [4*x*derivative(double(x)), -4*y*derivative(double(y))]])
    x,y = center
    inverse = jacobian(x,y).inv()
    pre = arb_mat([[inverse[i,j].mid() for j in range(2)] for i in range(2)])
    residual = pre*arb_mat([[character(x)-character(y)], [character(double(x))-character(double(y))]])
    ell = arb_mat([[1,0],[0,1]])-pre*jacobian(*box)
    assert abs(pre.det()) > 0 and box[0] < box[1]
    assert all(abs(residual[i,0]) < r/2 and sum(abs(ell[i,j]) for j in range(2)) < arb(1)/2
               for i in range(2))


def transport(path, clocks):
    result = acb(1)
    for i,j in zip(path, path[1:]):
        d,z = EDGES[tuple(sorted((i,j)))]
        z *= clocks.get(d, 1)
        result *= z if i < j else z.conjugate()
    return result


def cosine_candidates(v, windings):
    counts = ((1,6),(-4,3),(2,3),(-3,2),(6,1))
    traces = [sum(m*(v**(n*q)).real for q,m in counts) for n in range(1, windings+1)]
    roots = acb_poly([-1-traces[0], 0, 0, 8, -24, 0, 32]).roots(tol=arb("1e-30"))
    matches = []
    for z in roots:
        x = z.real
        if (z.imag.contains(0) and not (x > 1 or x < -1) and
                character(double(x)).overlaps(traces[1]) and
                (windings == 2 or character(4*x**3-3*x).overlaps(traces[2]))):
            matches.append(x)
    return matches


def read_cosine(v):
    matches = cosine_candidates(v, 3)
    assert len(matches) == 1
    return matches[0]


def clock_from_triangles(clocks, d, plus, minus):
    raw = EDGES[plus][1]
    assert EDGES[plus][0] == EDGES[minus][0] == d
    assert raw.conjugate().overlaps(EDGES[minus][1]) and raw.imag > 0 and raw.real > 0
    cp, cm = [read_cosine(transport([14,*pair,14], clocks)) for pair in (plus, minus)]
    result = acb((cp+cm)/(2*raw.real), (cm-cp)/(2*raw.imag))
    assert result.overlaps(clocks[d]) and result.rad() < arb("1e-25")
    return result


def verify():
    ctx.prec = 256
    winding_count()
    routing = {}
    for n in (11366, 11431, 2346312, 2346314):
        clocks = geo["phases"](acb.zeta_zero(n).imag)
        phase = clock_from_triangles(clocks, 724, (0,7), (1,6))
        clock_from_triangles(clocks, 804, (1,8), (0,8))
        routing[n] = (1+phase.real)/2
        print("零点、高度路由的规范环读数", n, routing[n].str(13))
    stiffness = gravity["cubic_coefficient"]()/(8*arb.pi())
    for i,j in ((11366,11431),(2346312,2346314)):
        difference = stiffness*(routing[i]-routing[j])
        assert not difference.contains(0)
        print("零点对、由规范环读出的每胞引力三阶差", i, j, difference.str(15))


if __name__ == "__main__":
    verify()
