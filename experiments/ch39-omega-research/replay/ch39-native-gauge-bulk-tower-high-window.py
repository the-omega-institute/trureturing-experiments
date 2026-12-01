#!/usr/bin/env python3
"""区间重放平坦四环面 SM 规范 KK 塔的高能窗排除。"""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
PAIRING = "ch39-rank-five-light-higgs-proper-time-bound.py"
PAIRING_HASH = "95a2c6e3a265a4c19b82e7af23b6377cb41edd2d637c90894b3678b8be19e069"
P = (5, -9, 4)
MU0, MU_MIN, MU_MAX, H_MAX = 10**3, 10**13, 10**17, 130
SPLIT, MASS_RATIO = 16, 256


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def dot(left, right):
    return sum(x*y for x, y in zip(left, right, strict=True))


def verify_inputs():
    assert sha256((HERE / PAIRING).read_bytes()).hexdigest() == PAIRING_HASH
    source = run_path(str(HERE / PAIRING))
    for name, digest in source["SOURCES"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    extension = run_path(str(HERE / (source["EXTENSION"] + ".py")))
    extension["check_flux_and_phases"]()
    fields = source["check_phase_reindexing"](extension)
    spacelike = run_path(str(HERE / (source["SPACELIKE"] + ".py")))
    _, required, _, _, _ = spacelike["spectrum_and_boundary"]()
    assert arb("40.06000838") < required < arb("40.06000839")
    assert tuple(q for _, q, _ in fields) == (1, -4, 2, -3, 6)
    return tuple(
        (F(q*q*nc*nw, 60), F(nc, 2)*(nw == 2), F(nw, 2)*(nc == 3))
        for (_, q, _), nc, nw in zip(fields, (3, 3, 3, 1, 1), (2, 1, 1, 2, 1), strict=True)
    )


def verify_weights(indices):
    assert sum(P) == 0 and sum(p for p in P if p > 0) == 9
    # Normalize the heat coefficient to one real scalar. The Lorentz trace
    # gives 4 from the connection and -24 from the spin term. FP is complex.
    vector = 4 - 24
    ghost = -2
    adjoint = (0, 2, 3)
    gauge_zero = tuple(F(vector + ghost, 6)*c for c in adjoint)
    gauge_kk = tuple(F(vector + ghost + 4, 6)*c for c in adjoint)
    wilson_one = tuple(F(c, 6) for c in adjoint)
    wilson_four = tuple(4*b for b in wilson_one)
    assert gauge_zero == (0, F(-22, 3), -11)
    assert gauge_kk == (0, -6, -9) and dot(P, gauge_kk) == 18
    assert wilson_four == (0, F(4, 3), 2) and dot(P, wilson_four) == -4
    assert F(vector + ghost + 1, 6) == F(-7, 2)  # Massive vector with its Goldstone.

    higgs = tuple(index/3 for index in indices[3])
    assert higgs == (F(1, 10), F(1, 6), 0) and dot(P, higgs) == -1
    sm = tuple(g + 2*family + h
               for g, family, h in zip(gauge_zero, map(sum, zip(*indices)), higgs))
    assert sm == (F(41, 10), F(-19, 6), -7) and dot(P, sm) == 21
    traces = tuple(dot(P, index) for index in indices)
    assert traces == (-9, 6, 3, -3, 3)
    quark, up, down, lepton, singlet = traces
    assert quark + up + down == lepton + singlet == 0
    paired_weight = 3 * F(4, 3) * (up + down + singlet)
    assert paired_weight == 48
    return paired_weight


def verify_torus():
    def square(n):
        return dot(n, n) + sum(n)**2

    minimal = {n for n in product((-1, 0, 1), repeat=4) if square(n) == 2}
    assert len(minimal) == 20
    assert sum(n > tuple(-v for v in n) for n in minimal) == 10
    assert all(square(n) % 2 == 0 for n in product((0, 1), repeat=4))
    x = ball(SPLIT)
    assert x >= 2*arb(20).sqrt() and (2**4 * 20**2) == 6400
    assert MU_MIN//2 > MU0


def verify_uniform_bounds(paired_weight):
    def heat_budget(x):
        return paired_weight*(1 + 4*x)**2*(1 + 16*x*x) + (1 + 4*x)**4

    e, pi = arb(1).exp(), arb.pi()
    light = F(H_MAX, MU0)
    assert 2*pi.sqrt() < 4 and arb(3).sqrt()/pi > ball(F(1, 2))
    assert F(H_MAX*SPLIT, MU_MIN) < F(1, 6)
    assert 2*H_MAX*MASS_RATIO < MU_MIN
    small_tail = 3*e*ball(F(H_MAX*SPLIT, MU_MIN))*ball(heat_budget(SPLIT))
    small_bound = ball(paired_weight*light) + small_tail
    assert small_tail < arb("1.44") and small_bound < arb("7.68")

    x = F(SPLIT)
    near = ball(light*heat_budget(x/MASS_RATIO)/x**4)*ball(F(1, 4)).exp()
    far = e*ball(F(2*MASS_RATIO*H_MAX, MU_MIN)*heat_budget(x)/x**4)
    gauge = arb(2).log()/(e*6400)
    assert near < arb("0.00020919") and far < arb("0.00023432")
    assert near + far < arb("0.000444") < 12*gauge

    # With sharp thresholds at mu/M <= 1/10, no nonzero gauge or Higgs
    # momentum enters, and each Dirac pairing has at most its light index.
    low_x = F(1, 10)
    shift = F(H_MAX, MU_MIN)*low_x
    assert arb(2).sqrt() - ball(shift) > ball(low_x)
    assert F(1, 2) - shift > low_x and F(1, 2) > low_x**2
    sharp_below = ball(paired_weight)*ball(1 + light).log()
    assert sharp_below < arb("5.867")
    print("uniform error, x <= 16:", small_bound)
    print("error and gauge exposure per x^4, x >= 16:", near + far, gauge)
    print("sharp error, x <= 1/10:", sharp_below)
    return sharp_below


def verify_window(sharp_below):
    centers = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
    widths = tuple(map(F, ("0.000027", "0.00003", "0.0030")))
    corner = tuple(g-h if p > 0 else g+h for p, g, h in zip(P, centers, widths))
    assert corner == tuple(map(F, ("0.467426", "0.63814", "1.0553")))
    pi = arb.pi()
    initial = 4*pi*ball(sum(p/g**2 for p, g in zip(P, corner)))
    assert arb("54.98397007989") < initial < arb("54.98397007990")
    t_min = ball(F(MU_MIN, MU0)).log()
    assert 0 < t_min < ball(F(MU_MAX, MU0)).log()

    for zero_count, spread, sharp_spread in ((4, "0.677", "0.709"), (0, "2.305", "2.337")):
        base = initial - (21-zero_count)*t_min/(2*pi)
        upper = base + arb("7.68")/(2*pi)
        sharp_upper = base + sharp_below/(2*pi)
        assert -upper/9 > arb(spread)
        assert -sharp_upper/9 > arb(sharp_spread)
        print(f"{zero_count} Wilson copies, p.A upper and spread lower:", upper, -upper/9)
        print(f"{zero_count} Wilson copies, sharp x <= 1/10 spread lower:", -sharp_upper/9)


def main():
    if not __debug__:
        raise SystemExit("区间复算需要启用 assert")
    ctx.prec, ctx.threads = 192, 1
    weights = verify_weights(verify_inputs())
    verify_torus()
    verify_window(verify_uniform_bounds(weights))


if __name__ == "__main__":
    main()
