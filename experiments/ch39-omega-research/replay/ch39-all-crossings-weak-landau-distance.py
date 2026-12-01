#!/usr/bin/env python3
"""Directed replay for the one-loop sharp-threshold weak distance bound."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
EXTENSION = "ch39-three-chiral-vectorlike-resonance-extension"
MATCHING = "ch39-relative-dirac-boundary-scheme"
SOURCE_HASHES = {
    f"{EXTENSION}.md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    f"{EXTENSION}.py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    f"{MATCHING}.md": "ec59ddfbf239ba9b8dd63636bb5b1828e6db63cea73ebaf3042648da9229818f",
    f"{MATCHING}.py": "c75ea1a9a4c38ff72b75e57f8bae4f8a8f0fb5c847c898ec5128f2ea4a8bd708",
    "ch39-native-gauge-bulk-tower-high-window.md":
        "628b512c80c758b83b93c8cd1cdc290edc0811b7b6eafa7764ae3e88f6aaa96b",
    "ch39-light-higgs-minimal-lepton-pair-count.md":
        "1b36876b162a967a822207bc3cb45144a334d83a74c97c9f6177442f474ac522",
    "ch39-light-higgs-minimal-lepton-pair-count.py":
        "ce713b064bde4f13f713098f51449afd87feb7efe46aa864044ff31f6b3dc2bd",
}
MU0, MU_MIN, MU_MAX, HIGGS_MAX = 10**3, 10**13, 10**17, 130
CENTER = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
HALFWIDTH = tuple(map(F, ("0.000027", "0.00003", "0.0030")))
P = (5, -9, 4)
SM = (F(41, 10), F(-19, 6), F(-7))
BETA_WEAK = -SM[1]
T_MAX = F("16.45117")
C2_MAX = F("193.92754")
X_MAX = F(13, 4)
SHIFT = F("1e-10")
HIGGS_ERROR = F("3e-8")
GAUGE_D = BETA_WEAK + 6 * 290


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def inverse_boundary(g):
    return 8 * arb.pi()**2 / ball(g)**2


def cayley_log(x):
    """Enclose log(x) using exact rational arithmetic for 1 <= x <= 2."""
    assert 1 <= x <= 2
    u = (x - 1) / (x + 1)
    terms = 48
    lower = 2 * sum(u**(2*k + 1) / (2*k + 1) for k in range(terms))
    tail = 2 * u**(2*terms + 1) / ((2*terms + 1) * (1 - u**2))
    return lower, lower + tail


def check_source_and_weights():
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    fields = run_path(str(HERE / f"{EXTENSION}.py"))["FIELDS"][:5]
    assert tuple(label for label, _, _ in fields) == ("Q", "U", "D", "L", "E")
    assert tuple(q * sign for _, q, sign in fields) == (1, 4, -2, -3, -6)
    dims = ((3, 2), (3, 1), (3, 1), (1, 2), (1, 1))
    weights = []
    for (_, q, _), (color, weak) in zip(fields, dims, strict=True):
        indices = (F(q*q*color*weak, 60), F(color, 2)*(weak == 2),
                   F(weak, 2)*(color == 3))
        weights.append(tuple(F(4, 3) * index for index in indices))
    assert tuple(map(sum, zip(*weights))) == (F(8, 3),) * 3
    assert tuple(dot(P, weight) for weight in weights) == (-12, 8, 4, -4, 4)
    assert weights[0][1] == 2 and weights[3][1] == F(2, 3)
    assert dot(P, (1, 1, 1)) == 0 and dot(P, SM) == 21
    assert dot(P, (F(1, 10), F(1, 6), 0)) == -1
    assert dot(P, (0, -6, -9)) == 18 and dot(P, (0, F(1, 3), F(1, 2))) == -1


def check_boundary():
    t_min, t_max = (arb(mu // MU0).log() for mu in (MU_MIN, MU_MAX))
    ft = ball(1 + F(HIGGS_MAX, MU0)).log()
    # Independently enclose the two logs used in the continuous-window proof.
    log_two = cayley_log(F(2))
    log_reduced_t_min = cayley_log(F(10**10, 2**33))
    ft_bounds = cayley_log(F(113, 100))
    t_min_bounds = tuple(33*a + b for a, b in zip(log_two, log_reduced_t_min))
    assert t_min_bounds[0] > F("23.02585092994")
    assert ft_bounds[1] < F("0.122217633")
    assert t_min.overlaps(ball(sum(t_min_bounds) / 2) + arb(0, ball(t_min_bounds[1] - t_min_bounds[0])))
    assert ft.overlaps(ball(sum(ft_bounds) / 2) + arb(0, ball(ft_bounds[1] - ft_bounds[0])))

    corners = (tuple(g + s*w for g, w, s in zip(CENTER, HALFWIDTH, signs))
               for signs in product((-1, 1), repeat=3))
    for corner in corners:
        c1, c2, c3 = map(inverse_boundary, corner)
        t0 = dot(P, (c1, c2, c3)) / 21
        assert ball("16.26339") < t0 < ball(T_MAX)
        assert 193 < c2 < ball(C2_MAX)
        assert c1 - ball(SM[0])*t_min < 267
    print("boundary and projection certified; 16.26339 < T0 < 16.45117")
    return t_min, t_max, ft


def check_kk():
    omega = arb(3).sqrt() / arb.pi()
    omega_long = arb(15).sqrt() / arb.pi()
    assert ball(F(1, 2)) < omega < omega_long
    # The box contains all oscillator levels with squared mass below X_MAX^2.
    assert 22 * omega > ball(X_MAX**2)
    levels = [(j*omega + k*omega_long, 8*(2 if j and k else 1))
              for j, k in product(range(22), repeat=2) if j or k]
    x = ball(X_MAX)
    full_exposure = sum(weight*(x / mass.sqrt()).log()
                        for mass, weight in levels if mass < x**2)
    assert full_exposure > 327
    assert ball(F(MU_MIN, 1) / X_MAX)*omega.sqrt() > MU0
    assert ball(F(HIGGS_MAX, MU_MIN) * X_MAX) < ball(SHIFT)*arb(2).sqrt()
    assert ball(1 - SHIFT)*arb(12).sqrt() > x
    assert x*(1 + ball(F(5000, MU_MIN))) < arb(12).sqrt()
    assert ball(1 - SHIFT)*arb(2).sqrt()*ball(F(MU_MIN, 1) / X_MAX) > MU0

    # k = |n|^2 + (sum n)^2 is even. Every |n_i| >= 4 gives k >= 16.
    shells = Counter()
    for n in product(range(-3, 4), repeat=4):
        k = sum(i*i for i in n) + sum(n)**2
        if 0 < k <= 10:
            assert k % 2 == 0
            shells[k] += 1
    assert sorted(shells.items()) == [(2, 20), (4, 30), (6, 60), (8, 60), (10, 120)]
    h_upper = sum(count*(x / (ball(1 - SHIFT)*arb(k).sqrt())).log()
                  for k, count in shells.items())
    assert 59 < h_upper < 60
    assert sum(shells.values()) * SHIFT / (1 - SHIFT) < HIGGS_ERROR
    total_higgs = 0
    found = []
    for k, count in sorted(shells.items()):
        total_higgs += count
        shifted_shell_squared = ball(k * (1 - SHIFT)**2)
        full_slope = sum(weight for mass, weight in levels if mass < shifted_shell_squared)
        assert full_slope >= 2 * total_higgs
        found.append(full_slope)
    assert found == [48, 192, 416, 768, 1168]
    print("KK: full-rank exposure at x=13/4 >", 327, "and extra Higgs exposure < 60")
    print("KK: full-rank slopes at shifted shells:", found, "total gauge modes <= 290")


def check_horizon(t_min, t_max, ft):
    f_cap = ball(F(HIGGS_MAX, MU_MIN))
    b_max = ball(C2_MAX) + ball(BETA_WEAK)*t_max
    b_min = 193 + ball(BETA_WEAK)*t_min
    u_min = 21*(t_min - ball(T_MAX))
    u_max = 21*(t_max - ball("16.26339"))
    zw_min = 17*t_min - 21*ball(T_MAX)
    c_max = ft/t_min
    assert b_max < 297 and u_min > 138 and u_max < 336
    assert u_min - 6*c_max*b_max - 6*f_cap*ball(BETA_WEAK) > 128
    assert u_min - 60 - 6*c_max*b_max - 6*f_cap*ball(BETA_WEAK) > 68
    assert ball(F(13, 6))*(u_min - 6*f_cap*ball(BETA_WEAK)) > (
        ball(C2_MAX) + ball(BETA_WEAK)*t_min)
    assert zw_min - ball(HIGGS_ERROR) - 6*c_max*(b_max + 360) - 6*f_cap*ball(GAUGE_D) > 25
    assert 17*(b_min - ball(F(4, 3))*t_max) > 6*u_max
    assert b_min > u_max/3

    bounds = {
        0: [(1508, "3.31e9"), (1147, "4.35e10"), (935, "5.34e11"),
            (796, "6.28e12"), (697, "7.17e13")],
        4: [(4008, "1.24e9"), (2203, "2.26e10"), (1536, "3.25e11"),
            (1188, "4.20e12"), (975, "5.13e13")],
    }
    pad = ball(HIGGS_ERROR) + 6*f_cap*ball(GAUGE_D)
    for copies, table in bounds.items():
        slope = BETA_WEAK - F(copies, 3)
        assert slope > 0
        for exponent, (distance_cap, loop_floor) in enumerate(table, start=13):
            mu = 10**exponent
            t = arb(mu // MU0).log()
            intercept = 21*ball(T_MAX) + pad
            denominator = (21 - copies)*t - intercept
            assert denominator > 0
            # Constant negative numerator of the derivative of mu times the log cap.
            assert -(21 - copies)*ball(C2_MAX) - ball(slope)*intercept < 0
            energy_cap = 6*HIGGS_MAX*(ball(C2_MAX) + ball(slope)*t)/denominator
            log_cap = energy_cap / mu
            assert 0 < log_cap < 1
            assert energy_cap/(1 - log_cap) < distance_cap < 5000
            assert 1/(2*log_cap) > ball(loop_floor)
            if exponent == 13 and copies == 0:
                assert (energy_cap/2)/(1 - log_cap/2) < 754
            print(f"mu=1e{exponent} GeV, Wilson copies <= {copies}: "
                  f"distance < {distance_cap} GeV, loop parameter > {loop_floor}")

    first_t = arb(17)
    first_mu = MU0 * first_t.exp()
    first_f = ball(HIGGS_MAX) / first_mu
    assert 21*(first_t - ball(T_MAX)) - 6*ft*(ball(C2_MAX)/first_t + ball(BETA_WEAK)) > (
        6*first_f*ball(BETA_WEAK))


def check_witness():
    mu, h, pairs = 10**14, 100, 48 * 10**12
    t = arb(mu // MU0).log()
    b2 = inverse_boundary(CENTER[1]) + ball(BETA_WEAK)*t
    b_before = ball(2*pairs + F(10, 3) - BETA_WEAK)
    turn_on = (1 + ball(F(h, mu))).log()
    # The final dual L opens at mu+h. Its singlet partner carries no weak index.
    b_after = b_before + ball(F(2, 3))
    for z, m in product(("99.05", "99.08"), (30000, 40000)):
        # Y falls with z and rises with m throughout the source root box.
        y = b2 - 2*pairs*(arb(mu)/(mu - ball(z))).log()
        y -= ball(F(2, 3))*(4*(arb(mu)/arb(m**2 + h**2).sqrt()).log()
                           + (arb(mu)/(mu - h)).log())
        assert y - b_before*turn_on > 0
        pole_log = turn_on + (y - b_before*turn_on)/b_after
        distance = mu*(pole_log.exp() - 1)
        assert ball("125.5") < distance < ball("126.5"), distance
        assert b_before/(2*y) > ball("3.95e11")
    print("continuous-phase source witness: 125.5 < distance/GeV < 126.5")


def main():
    ctx.prec, ctx.threads = 192, 1
    check_source_and_weights()
    t_min, t_max, ft = check_boundary()
    check_kk()
    check_horizon(t_min, t_max, ft)
    check_witness()


if __name__ == "__main__":
    main()
