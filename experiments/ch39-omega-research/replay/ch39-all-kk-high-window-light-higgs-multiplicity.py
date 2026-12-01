#!/usr/bin/env python3
"""Certify the all-scale sharp-threshold short-line bound with Arb."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
RESONANCE = "ch39-three-chiral-vectorlike-resonance-extension"
SOURCE_HASHES = {
    RESONANCE + ".md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    RESONANCE + ".py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.md":
        "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
    "ch39-relative-dirac-boundary-scheme.md":
        "ec59ddfbf239ba9b8dd63636bb5b1828e6db63cea73ebaf3042648da9229818f",
    "ch39-rank-five-input-box-two-doublets.md":
        "fc0866350117fde45e936c1f9ed54957b8c25c12d39e70507b1a61530b32bb4e",
    "ch39-hypercharge-from-native-short-flavor-line.md":
        "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
    "ch39-light-higgs-minimal-lepton-pair-count.md":
        "1b36876b162a967a822207bc3cb45144a334d83a74c97c9f6177442f474ac522",
}
MU0, MU_MIN, MU_MAX, H_MAX = 1000, 10**13, 10**17, 130
P = (5, -9, 4)
B_SM = (F(41, 10), F(-19, 6), F(-7))
G_LOW = tuple(map(F, ("0.467426", "0.63808", "1.0553")))
G_HIGH = tuple(map(F, ("0.467480", "0.63814", "1.0613")))
FIRST_RATIO = F("3.18")
FINAL_RATIO = F("0.7303")
COARSE_LINES = 200_000_000
FINAL_LINES = 207_644_613_272


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def verify_spectrum_inputs():
    for name, digest in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    source = run_path(str(HERE / (RESONANCE + ".py")))
    fields = source["FIELDS"]
    assert tuple(name for name, _, _ in fields) == ("Q", "U", "D", "L", "E", "N")
    assert source["MU0"] == MU0
    eps_q, eps_u, eps_d, eps_l, eps_e, _ = (q*eps for _, q, eps in fields)
    assert (eps_u-eps_q, eps_d-eps_q, eps_e-eps_l) == (3, -3, -3)
    assert all((eps*s-s).denominator == 1
               for _, _, eps in fields for s in (F(0), F(1, 2)))

    def trace(q, color, weak):
        return (F(3, 5)*F(q, 6)**2*color*weak,
                F(color, 2) if weak == 2 else 0,
                F(weak, 2) if color == 3 else 0)

    dims = ((3, 2), (3, 1), (3, 1), (1, 2), (1, 1), (1, 1))
    traces = (trace(q, color, weak)
              for (_, q, _), (color, weak) in zip(fields, dims, strict=True))
    dirac = tuple(tuple(F(4, 3)*x for x in tr) for tr in traces)
    higgs = tuple(x/3 if x else F(0) for x in trace(3, 1, 2))
    assert tuple(map(sum, zip(*dirac))) == (F(8, 3),)*3
    assert tuple(dot(P, field) for field in dirac) == (-12, 8, 4, -4, 4, 0)
    assert (6*dirac[0][1], 6*dirac[3][1]) == (12, 4)
    assert higgs == (F(1, 10), F(1, 6), 0) and dot(P, higgs) == -1
    assert sum(P) == 0 and dot(P, B_SM) == 21

    # The fluxes are ordered by 12, 13, 14, 23, 24, 34.
    u, v = (1, 0, 0, 0, 0, 0), (0, 1, -1, 1, -1, 3)
    w = tuple(-x-y for x, y in zip(u, v, strict=True))

    def flux_matrix(entries):
        a, b, c, d, e, f = entries
        return ((0, a, b, c), (-a, 0, d, e), (-b, -d, 0, f), (-c, -e, -f, 0))

    inverse_metric = tuple(tuple(1+(i == j) for j in range(4)) for i in range(4))

    def sum_skew_squares(flux):
        raised = tuple(tuple(dot(row, col) for col in zip(*flux_matrix(flux)))
                       for row in inverse_metric)
        return F(-sum(raised[i][j]*raised[j][i] for i, j in product(range(4), repeat=2)), 2)

    assert tuple(map(sum_skew_squares, (u, v, w))) == (3, 15, 18)
    a, b, c, d, e, f = w
    assert a*f-b*e+c*d == 3 and 5*3**2 == 3*15
    for vector in ((1, -1, 0, 0), (3, 0, 1, 1)):
        assert all(dot(row, vector) == 0 for row in flux_matrix(v))
        assert dot((0, 0, 1, -1), vector) == 0


def verify_weak_cutoff(beta_u, beta_v, weak_max):
    radius = ball(FIRST_RATIO)
    # Every activated pair at the comparison scale lies in this box.
    assert 19*beta_u > radius**2 and 9*beta_v > radius**2
    assert MU_MIN*beta_u.sqrt() > MU0*radius
    exposure, pairs, degeneracy = arb(0), 0, 0
    for k, l in product(range(19), range(9)):
        if k == l == 0:
            continue
        square = k*beta_u+l*beta_v
        if square > radius**2:
            continue
        assert square < radius**2
        multiplicity = 3 if k*l == 0 else 6
        pairs += 1
        degeneracy += multiplicity
        exposure += multiplicity*(radius/square.sqrt()).log()
    weak = ball(F(8, 3))*exposure
    assert (pairs, degeneracy) == (88, 450)
    assert ball("299.79") < weak < ball("299.80")
    assert weak > weak_max
    print("Full-rank line at r=3.18: 88 positive Landau pairs, 450 Dirac layers per representation")
    print("Full-rank line weak expenditure at r=3.18:", weak)


def verify_scalar_envelope():
    shift = F(H_MAX, MU_MIN)*FIRST_RATIO
    assert (FIRST_RATIO+shift)**2 < 11
    shells = Counter()
    for n in product(range(-3, 4), repeat=4):
        square = dot(n, n)+sum(n)**2
        assert square % 2 == 0
        if 0 < square <= 10:
            shells[square] += 1
    assert shells == {2: 20, 4: 30, 6: 60, 8: 60, 10: 120}
    exposure = arb(0)
    for square, count in sorted(shells.items()):
        lower_mass = arb(square).sqrt()-ball(shift)
        assert 0 < lower_mass < ball(FIRST_RATIO)
        exposure += count*(ball(FIRST_RATIO)/lower_mass).log()
    assert exposure < ball("53.48")
    print("Nonzero scalar shell counts:", dict(sorted(shells.items())))
    print("Uniform extra scalar exposure upper bound:", exposure)
    return exposure


def verify_lattice_cutoff(beta_u, weak_max):
    def norm2(x, y):
        return F(4, 3)*(x*x+y*y)+F(2, 3)*x*y

    assert norm2(1, -1) == 2 and norm2(1, 1) == F(10, 3)
    center = F(2, 5), F(2, 5)
    covering_square = F(8, 15)
    for vertex in ((0, 0), (1, 0), (0, 1)):
        assert norm2(*(a-b for a, b in zip(center, vertex, strict=True))) == covering_square
    assert FINAL_RATIO**2 > covering_square
    covering_radius = ball(covering_square).sqrt()
    assert MU_MIN*covering_radius > MU0*ball(FINAL_RATIO)
    weak = 2*COARSE_LINES*(ball(FINAL_RATIO)/covering_radius).log()
    assert weak > arb(1783) and weak > weak_max
    assert ball(FINAL_RATIO**2) < beta_u
    assert (FINAL_RATIO*(1+F(H_MAX, MU_MIN)))**2 < 2
    assert 2*FINAL_RATIO < 2 and (2*FINAL_RATIO)**2 < norm2(1, 1)
    print("Weak expenditure forced at r=0.7303 by the coarse count:", weak)


def main():
    ctx.threads, ctx.prec = 1, 192
    verify_spectrum_inputs()
    pi = arb.pi()
    beta_u, beta_v = arb(3).sqrt()/pi, arb(15).sqrt()/pi
    t_min, t_max = arb(MU_MIN//MU0).log(), arb(MU_MAX//MU0).log()
    inverse = tuple(tuple(8*pi**2/ball(g)**2 for g in endpoints)
                    for endpoints in zip(G_LOW, G_HIGH, strict=True))
    corners = tuple(product(*inverse))
    p_max = dot(P, (inverse[0][0], inverse[1][1], inverse[2][0]))
    assert sum(dot(P, corner) < p_max for corner in corners) == 7
    required = ball(dot(P, B_SM))*t_min-p_max
    weak_boundary = inverse[1][0]
    weak_slope = ball(-B_SM[1])
    weak_max = weak_boundary+weak_slope*t_max
    assert ball("138.06839") < required < ball("138.06840")
    assert ball("296.00880") < weak_max < ball("296.00881")
    verify_weak_cutoff(beta_u, beta_v, weak_max)
    scalar = verify_scalar_envelope()

    delta_0 = ball(1+F(H_MAX, MU0)).log()
    delta_mu = ball(1+F(H_MAX, MU_MIN)).log()
    chord = 6*(weak_boundary/t_min+weak_slope)*delta_0
    assert chord < ball("8.49816")
    # At r<3.18 each coordinate ranges over at most 7 integers and k<=18.
    assert 2*FIRST_RATIO < 7
    assert ball(FIRST_RATIO**2) < 19*beta_u
    coarse_layers = 7**2*(1+2*18)
    assert coarse_layers == 1813
    coarse_lines = (required-chord-scalar)/(16*coarse_layers*delta_mu)
    assert coarse_lines > COARSE_LINES
    print("Required projected correction:", required)
    print("Weak budget ceiling:", weak_max)
    print("Chord term bounded by weak positivity:", chord)
    print("Coarse strict multiplicity lower bound:", coarse_lines)

    verify_lattice_cutoff(beta_u, weak_max)
    # Three free momenta per anchor, weights 12 and 4, no excited layers.
    final_lines = (required-chord)/(3*(12+4)*delta_mu)
    assert final_lines > FINAL_LINES-1
    assert final_lines < FINAL_LINES
    print("Final strict multiplicity lower bound:", final_lines)
    print("PASS: any positive high-window crossing needs N >=", FINAL_LINES)


if __name__ == "__main__":
    main()
