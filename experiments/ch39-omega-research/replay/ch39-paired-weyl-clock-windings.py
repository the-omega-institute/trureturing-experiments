"""用两个相位互为镜像的原三角环联合辨识，一个钟恰需两边各两次连续绕行。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx
import sympy as sp

base = run_path(str(Path(__file__).with_name("ch39-weyl-triangles-regge-clock.py")))
F = base["character"]
geo = base["geo"]
PAIRS = {724: ((0,7), (1,6), sp.Rational(299, 301)),
         804: ((1,8), (0,8), sp.Rational(1583, 1591))}


def ellipse(u, v, k):
    return u*u+v*v-2*k*u*v+k*k-1


def global_separation():
    u, v = sp.symbols("u v")
    g1 = sp.cancel((F(u)-F(v))/(u-v))
    g2 = sp.cancel((F(2*u*u-1)-F(2*v*v-1))/(u-v))
    exceptional = sp.Poly(sp.resultant(g1, g2, v), u).sqf_part().as_expr()
    assert sp.degree(exceptional, u) == 41
    for _, _, k in PAIRS.values():
        for angle in (k, 2*k*k-1):
            possible = sp.resultant(exceptional.subs(u, v), ellipse(u, v, angle), v)
            assert sp.degree(possible, u) == 82
            assert sp.degree(sp.gcd(exceptional, possible), u) == 0
        # 已知第一个余弦为 t 时，另一环的两个可能余弦在 t 的两个有理取值上交换 F 的次序。
        def divided(t):
            a = k*t
            b = sp.sqrt((1-k*k)*(1-t*t))
            return sp.simplify((F(a+b)-F(a-b))/(2*b))
        assert divided(sp.Rational(1, 4)) > 0 and divided(sp.Rational(3, 8)) < 0


def decode(clocks, d):
    plus, minus, k = PAIRS[d]
    first, second = [base["cosine_candidates"](base["transport"]([14,*edge,14], clocks), 2)
                     for edge in (plus, minus)]
    pairs = [(a,b) for a in first for b in second if ellipse(a,b,arb(str(k))).contains(0)]
    assert len(pairs) == 1
    a,b = pairs[0]
    raw = base["EDGES"][plus][1]
    assert (2*raw.real*raw.real-1).contains(arb(str(k)))
    phase = acb((a+b)/(2*raw.real), (b-a)/(2*raw.imag))
    assert phase.overlaps(clocks[d]) and phase.rad() < arb("1e-25")
    return phase


if __name__ == "__main__":
    ctx.prec = 256
    global_separation()
    for n in (11366, 11431, 2346312, 2346314):
        clocks = geo["phases"](acb.zeta_zero(n).imag)
        for d in PAIRS:
            print("编号、弦距、四个实迹恢复的钟相", n, d, decode(clocks, d).str(11))
