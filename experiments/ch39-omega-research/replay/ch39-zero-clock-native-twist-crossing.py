#!/usr/bin/env python3
"""Exact and Arb checks for the short-line pullback and the rank-five crossing."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations, product
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCE_HASHES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-global-finite-energy-dirac-threshold-window.py":
        "23bbb9bdc22623f13fa1294c5fbbb7e5c264b9588818d83220ee864b13443ff5",
    "ch39-global-finite-energy-dirac-threshold-window.md":
        "a681820d4bd909a3f8caa3cf914bc4f9c0253ddd229e1dfff3503941dd0de9f1",
    "ch39-actual-zero-native-gauge-threshold-resonance-density.md":
        "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
    "ch39-hypercharge-from-native-short-flavor-line.md":
        "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.md":
        "499b80d3b275da55e1aaf3f72841c330f3a749621ace9034221feef36b76ea3c",
    "ch39-minimum-integral-null-pullback-hypercharge.md":
        "435c593fc70f5618263c00a23def676487c200ff73329861ad294f9ac5160132",
    "ch39-native-plaquette-finite-wilson-flavor-kinetic.md":
        "4b36faf1819f3062e8b7aeafd340b926ab29ef10ebe75c08a9661181cc36de03",
    "ch39-native-three-mode-magnetic-translation-yukawa.md":
        "9bdff666d5adadaec9bf025ca13384e13fea82c49eb94fd9bdd38adbe765cc69",
}

P = (F(1, 3), F(1, 6))
LO, HI = F(2, 10**13), F(3, 10**13)
R_LO, R_HI = F(73, 10**14), F(112, 10**14)
KK_LO, KK_HI = 10**16, 3 * 10**16
SWAP = ((0, 0), (0, 0), (0, 1), (1, 0))
EQUIVARIANT = ((1, 1), (1, 1), (-2, -1), (-1, -2))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def mod_one(phase):
    return tuple(coordinate % 1 for coordinate in phase)


def short_phase(z, columns, line, q, eps):
    x, y = z
    return (
        line * eps * (x + dot(z, columns[2])) + q * (x - y),
        line * eps * (y + dot(z, columns[3])) - q * (x - y),
    )


def check_pullbacks():
    # A column lists its two nonzero components, in the short null plane.
    assert mod_one(tuple(dot(P, c) for c in SWAP)) == (0, 0, F(1, 6), F(1, 3))
    assert mod_one(tuple(dot(P, c) for c in EQUIVARIANT)) == (
        F(1, 2), F(1, 2), F(1, 6), F(1, 3)
    )

    steps = tuple(tuple(int(i == j) for i in range(4)) for j in range(4)) + ((-1,) * 4,)

    def curvature(left, right):
        return left[0] * right[1] - left[1] * right[0]

    faces = tuple(combinations(range(5), 2))
    orbit = set()
    stabilizer = set()
    for perm in permutations(range(5)):
        if sum(perm[i] > perm[j] for i, j in faces) % 2:
            continue
        transformed = tuple(curvature(steps[perm[i]], steps[perm[j]]) for i, j in faces)
        orbit.add(transformed)
        if transformed == tuple(curvature(steps[i], steps[j]) for i, j in faces):
            stabilizer.add(perm)

    assert len(orbit) == 20
    assert {perm[:2] + perm[4:] for perm in stabilizer} == {
        (0, 1, 4), (1, 4, 0), (4, 0, 1)
    }
    assert all(perm[2:4] == (2, 3) for perm in stabilizer)
    for columns, commutes in ((SWAP, False), (EQUIVARIANT, True)):
        fifth = tuple(-sum(row) for row in zip(*columns))
        images = (*columns, fifth)
        assert all(
            all(images[i] == images[perm[i]] for i in range(5))
            for perm in stabilizer
        ) == commutes

    # A swap on the short basis forces the fifth column condition 3a = (-1,-1).
    assert all(sum(row[2:]) % 3 for row in zip(*SWAP))
    # Matching the two short phases at P forces odd holonomy numerator on each
    # of d1,d2,d5. Enumerate the three possibilities for that numerator mod 6.
    assert tuple(k for k in range(6) if (3 * k + 1 + 2) % 6 == 0) == (1, 3, 5)
    print("short-flux orbit", len(orbit), "stabilizer", len(stabilizer))


def check_phases_and_gaps(fields):
    original = ((0, 0),) * 4
    sixth_turns = (
        ((3, 0), (4, 2), (4, 2)),
        ((0, 3), (5, 1), (5, 1)),
        ((0, 3), (5, 1), (5, 1)),
        ((5, 4), (0, 0), (0, 0)),
        ((4, 5), (3, 3), (3, 3)),
        ((4, 5), (3, 3), (3, 3)),
    )
    branches = ((original, 1), (SWAP, 1), (SWAP, -1))
    for (name, q, eps), expected in zip(fields, sixth_turns, strict=True):
        center = tuple(mod_one(short_phase(P, cols, line, q, eps))
                       for cols, line in branches)
        assert tuple(tuple(6 * value for value in phase) for phase in center) == expected
        assert tuple(index for index, phase in enumerate(center) if phase == (0, 0)) == (
            (1, 2) if name == "L" else ()
        )

        for (cols, line), phase in zip(branches, center):
            linear = (short_phase((1, 0), cols, line, q, eps),
                      short_phase((0, 1), cols, line, q, eps))
            determinant = linear[0][0] * linear[1][1] - linear[0][1] * linear[1][0]
            assert determinant == ((1 + 2 * eps * q) if cols == original else 4 * line * eps * q)
            assert (determinant == 0) == (name == "N" and cols != original)
            if phase != (0, 0):
                center_distance = max(min(r, 1-r) for r in phase)
                perturbation = max(sum(map(abs, row)) for row in zip(*linear)) * HI
                assert center_distance - perturbation > F(1, 10)
            if cols != original:
                for z in ((1, 0), (0, 1)):
                    assert short_phase(z, EQUIVARIANT, line, q, eps) == tuple(
                        -value for value in reversed(short_phase(z, cols, line, q, eps))
                    )
        print(name, "short phases at p in sixth-turns", expected)

    # (x+y) is in (1/2,1), where a shared neutral phase cannot be half integral.
    assert F(1, 2) < F(1, 2) + 2*LO < F(1, 2) + 2*HI < 1
    assert 2 * (F(1, 2) - 3*(HI-LO))**2 > F(49, 100)  # minimal Higgs kinetic spectrum
    mass_squared_low = F(10, 3) * (2*LO)**2
    mass_squared_high = max(
        F(10, 3) * (dx+dy)**2 + 18*(dx-dy)**2 for dx, dy in product((LO, HI), repeat=2)
    )
    assert R_LO**2 < mass_squared_low < mass_squared_high < R_HI**2
    assert 2*HI + 3*(HI-LO) < F(1, 10)  # deviation in either light coordinate
    assert F(1, 3) - HI > F(1, 4) and 2 * F(1, 8) * F(1, 4)**2 > F(1, 100)
    assert (HI - LO)**2 == F(1, 10**26)
    print("box Haar area", (HI - LO)**2, "light m/M bounds", (R_LO, R_HI))

    real_numerators = (745, 505, 465)
    radicands = tuple(867**2 - a*a for a in real_numerators)
    assert radicands == (196664, 496664, 535464)
    assert all((2*a) % 867 for a in real_numerators)
    assert all(isqrt(n)**2 != n for n in (
        *radicands, *(a*b for a, b in combinations(radicands, 2))
    ))

    # Same flux and Wilson kinetic weights as the fixed rank-five construction.
    u = (1, 0, 0, 0, 0, 0)
    v = (0, 1, -1, 1, -1, 3)
    w = tuple(-a-b for a, b in zip(u, v))
    pairs = tuple(combinations(range(4), 2))
    long_periods = ((1, -1, 0, 0), (3, 0, 1, 1))
    for period in long_periods:
        for k in range(4):
            assert sum(f*(period[i]*int(j == k) - period[j]*int(i == k))
                       for (i, j), f in zip(pairs, v)) == 0
        assert period[2] - period[3] == 0
    assert tuple(dot(period, (1, 0, -3, 0)) for period in long_periods) == (1, 0)
    assert tuple(dot(period, (0, 0, 1, 0)) for period in long_periods) == (0, 1)
    assert tuple(sum(F(f, 2)*period[i]*period[j] for (i, j), f in zip(pairs, v))
                 for period in long_periods) == (0, F(3, 2))

    fluxes = (u, v, w, u, tuple(-a for a in u))
    assert tuple(map(sum, zip(*fluxes))) == (0,) * 6
    assert tuple(a*f - b*e + c*d for a, b, c, d, e, f in fluxes) == (0, 0, 3, 0, 0)
    counts = []
    for a, b, c, d, e, f in fluxes:
        faces = (a, b, c, d, e, f, -a-b-c, a-d-e, b+d-f, c+e+f)
        assert max(map(abs, faces)) < 169
        counts.append(faces.count(0))
    assert counts == [7, 3, 0, 7, 7]
    assert 3*(17 + 7**2) - 5*(17 + 3**2) - 4*17 == 0


def check_crossing(prior, required_j):
    rational, exposure = prior["arb_fraction"], prior["exposure"]
    between = prior["between"]
    mu0, pi = arb(prior["MU0"]), arb.pi()
    ai = tuple(4*pi/rational(g)**2 for g in ("0.467453", "0.63811", "1.0583"))
    b23 = rational(F(23, 6))
    j_weight = 44/(15*pi)
    w_star = required_j/j_weight
    t_star = (2*pi*(ai[1]-ai[2]) - 2*w_star/3)/b23
    margin = arb("0.01")
    t_lo, t_hi = t_star - margin, t_star + margin
    between(t_star, "24.63564604", "24.63564605")
    between(mu0*t_star.exp(), "5.00178e13", "5.00179e13")

    assert (arb(KK_LO)/(mu0*t_hi.exp()))**2 > 10**4
    assert 1 + (32*pi).sqrt() < 12
    assert arb(3).sqrt()/pi > arb("0.5")
    assert 1 + 2/(arb("0.5").exp()-1) < 5
    assert 12/(1-arb("-0.5").exp())**2 < 80 and 4*144*5 + 80 < 3000
    heavy = 2*30/(3*pi) * arb("-99.99").exp()
    heavy_derivative = 4*3000/(3*pi) * arb("-99.99").exp()
    assert heavy < arb("2.4e-43") and heavy_derivative < arb("5e-41")
    j_error = rational(F(111, 5))*heavy
    f_error = 2*heavy + rational(F(5, 44))*j_error
    t_error = 2*pi*f_error/b23
    f_margin = b23*margin/(2*pi) - f_error
    assert f_margin > arb("0.006") and t_error < arb("1e-40")
    between(ai[2]+7*t_lo/(2*pi)-heavy, "38.65", "38.68")
    between(ai[2]+7*t_hi/(2*pi)+heavy, "38.65", "38.68")

    m_lo, m_hi = rational(KK_LO*R_LO), rational(KK_HI*R_HI)
    assert mu0 < m_lo < m_hi < mu0*t_lo.exp()
    # All light masses satisfy -dW/dlog(M) > .99 and 0 <= dW/dt <= 1.
    drop = (-(m_hi/(mu0*t_lo.exp()))**2).exp() - (-(m_lo/mu0)**2).exp()
    assert drop > arb("0.99")
    j_derivative_error = rational(F(111, 5))*heavy_derivative
    f_derivative_error = 2*heavy_derivative + rational(F(5, 44))*j_derivative_error
    assert b23/(2*pi)-f_derivative_error > arb("0.60")
    t_slope = f_derivative_error / arb("0.60")
    assert -2*j_weight*drop + j_derivative_error + (
        2*j_weight + j_derivative_error
    )*t_slope < arb("-1.8")
    # Two interior diagonal points have r in the ratio 29/21.
    assert 2*j_weight*(drop*rational(F(29, 21)).log()-2*t_error) - 2*j_error > arb("0.5")

    print("F faces > +0.006, < -0.006", "t error <", t_error)
    print("PT tail per inverse coupling <", heavy, "derivative bound <", heavy_derivative)
    cases = (
        ("sharp", False, "0.88", "-0.32", "18248.61", "18248.62"),
        ("proper-time", True, "0.34", "-0.85", "13673", "13675"),
    )
    for label, proper, low_face, high_face, equal_lo, equal_hi in cases:
        error_j = j_error if proper else arb(0)
        error_t = t_error if proper else arb(0)
        lower = 2*j_weight*exposure(rational(KK_LO*R_HI), t_lo, proper) - required_j - error_j
        upper = 2*j_weight*exposure(rational(KK_HI*R_LO), t_hi, proper) - required_j + error_j
        assert lower > arb(low_face) and upper < arb(high_face), (label, lower, upper)
        assert 2*exposure(arb(equal_lo), t_star-error_t, proper) > w_star + error_j/j_weight
        assert 2*exposure(arb(equal_hi), t_star+error_t, proper) < w_star - error_j/j_weight
        print(label, "J minimum on low-M face >=", lower, "maximum on high-M face <=", upper)
        print(label, "individual light mass at crossing (GeV)", (equal_lo, equal_hi))
    print("t_star, mu_star (GeV), W_star", t_star, mu0*t_star.exp(), w_star)


def main():
    ctx.threads, ctx.prec = 1, 192
    for file, digest in SOURCE_HASHES.items():
        assert sha256((HERE / file).read_bytes()).hexdigest() == digest, file
    prior = run_path(str(HERE / "ch39-three-chiral-vectorlike-resonance-extension.py"))
    boundary = run_path(str(HERE / "ch39-global-finite-energy-dirac-threshold-window.py"))
    required_j, _, _ = boundary["check_spectrum_and_boundary"]()
    check_pullbacks()
    check_phases_and_gaps(prior["FIELDS"])
    check_crossing(prior, required_j)


if __name__ == "__main__":
    main()
