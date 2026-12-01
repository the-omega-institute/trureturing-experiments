#!/usr/bin/env python3
"""Arb replay of periodic SU(5) gauge and Higgs thresholds on the native torus."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
EXTENSION = "ch39-three-chiral-vectorlike-resonance-extension.py"
SPACELIKE = "ch39-spacelike-vacuum-polarization-dirac-thresholds.py"
SOURCES = {
    EXTENSION: "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    SPACELIKE: "37052827c995e39cb74ace1f28997a5a438d8c4a6449135fbda95734dea028da",
}
MU0, MU_MIN, MU_MAX, H_MAX, X_MAX = 10**3, 10**13, 10**17, 130, 16
CENTERS = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
WIDTHS = tuple(map(F, ("0.000027", "0.00003", "0.0030")))
P = (5, -9, 4)
Q = (95, -273, 178)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def between(value, low, high):
    assert ball(low) < value < ball(high), (value, low, high)


def verify_sources():
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    source = run_path(str(HERE / SPACELIKE))
    center, lower, upper, weight, _ = source["spectrum_and_boundary"]()
    inputs = (CENTERS, corner(weight), corner(tuple(-w for w in weight)))
    projection = tuple(map(ball, weight))
    for couplings, expected in zip(inputs, (center, lower, upper), strict=True):
        residual = -dot(projection, inverse_couplings(couplings)) - expected
        assert residual.contains(0)
    extension = run_path(str(HERE / EXTENSION))
    extension["check_flux_and_phases"]()


def corner(weight):
    return tuple(g - e if w > 0 else g + e
                 for g, e, w in zip(CENTERS, WIDTHS, weight, strict=True))


def inverse_couplings(couplings):
    return tuple(4 * arb.pi() / ball(g)**2 for g in couplings)


def beta_vectors():
    # Index of the complex representation (3,2)_{-5/6}, then its conjugate.
    broken = (2 * F(3, 5) * F(5, 6)**2 * 6, 2 * F(3, 2), 2)
    unbroken = (0, 2, 3)
    gauge_factor = F(4 - 24 - 2 + 4, 6)  # connection, spin, FP, internal
    gauge = tuple(gauge_factor * t for t in unbroken)
    gauge_xy = tuple(gauge_factor * t for t in broken)
    higgs_d = (F(3, 5) * F(1, 2)**2 * 2 / 3, F(1, 6), 0)
    higgs_t = (F(3, 5) * F(1, 3)**2, 0, F(1, 6))
    wilson = tuple(F(4 * t, 6) for t in unbroken)
    family = (4, 4, 4)  # three chiral families
    vectors = (gauge, gauge_xy, higgs_d, higgs_t, wilson, family)
    assert tuple(map(sum, zip(unbroken, broken, strict=True))) == (5, 5, 5)
    assert tuple(map(sum, zip(*vectors[:4], strict=True))) == (F(-89, 6),) * 3
    assert tuple(dot(P, vector) for vector in vectors) == (18, -18, -1, 1, -4, 0)
    assert tuple(dot(Q, vector) for vector in vectors) == (36, -36, -36, 36, -8, 0)
    assert sum(Q) == 0 and sum(w for w in Q if w > 0) == 273
    assert tuple(g + f + h - z for g, f, h, z in zip(gauge, family, higgs_d, wilson,
                                                      strict=True)) == (F(41, 10), F(-19, 6), -7)
    return vectors


def verify_global_bound():
    # Width of each paired spectrum difference for all mu/M <= X_MAX.
    error = 2 * (ball(F(H_MAX, MU0))
                 + 3 * arb(1).exp() * ball(F(H_MAX * X_MAX, MU_MIN)) * (1 + 4 * X_MAX)**4)
    largest_initial = dot(Q, inverse_couplings(corner(Q)))
    smallest_initial = dot(Q, inverse_couplings(corner(tuple(-w for w in Q))))
    projection_error = 36 * error / (2 * arb.pi())
    projection_upper = largest_initial + projection_error
    between(error, "0.32055", "0.32056")
    between(smallest_initial, "-977.433", "-977.432")
    between(largest_initial, "-951.940", "-951.939")
    between(projection_upper, "-950.104", "-950.102")
    assert -projection_upper / 273 > ball("3.48")
    assert F(5 * H_MAX, 3) < MU0 and F(2 * H_MAX, 3) < MU0
    assert arb(2).sqrt() * 10 * MU_MIN / 3 - ball(F(5 * H_MAX, 3)) > MU_MIN
    print("max paired exposure error:", error.str(12))
    print("max projected A:", projection_upper.str(12))


def verify_mass_branches():
    root_two = arb(2).sqrt()
    for residue in range(3):
        for epsilon in (F(-1, 10**10), F(0), F(1, 10**10)):
            d = (residue + epsilon) / 3
            x_phase = 5 * d - round(5 * d)
            t_phase = 2 * d - round(2 * d)
            assert x_phase - t_phase == epsilon
            if residue == 0:
                assert abs(x_phase) == 5 * abs(epsilon) / 3
                assert abs(t_phase) == 2 * abs(epsilon) / 3
            else:
                assert abs(abs(x_phase) - F(1, 3)) == 5 * abs(epsilon) / 3
                assert abs(abs(t_phase) - F(1, 3)) == 2 * abs(epsilon) / 3
            assert abs(abs(x_phase) - abs(t_phase)) <= abs(epsilon)
    heavy_benchmark = root_two * 10**15 / 3 - ball(F(5 * H_MAX, 3))
    assert heavy_benchmark / H_MAX > ball("3.62e12")
    assert H_MAX / heavy_benchmark < ball("2.76e-13")


def lattice_orbits(radius):
    # Squared norm is N + 2s delta + 2s² for shift s(0,0,1,-1).
    return Counter((sum(v*v for v in n) + sum(n)**2, n[2] - n[3])
                   for n in product(range(-radius, radius + 1), repeat=4))


def e1(z):
    if z > 256:
        return arb(0).union((-z).exp() / z)
    return z.expint(1)


def spectrum_sum(orbits, radius, phase, scale_ratio, log_range, proper_time):
    assert abs(phase) < ball("0.5")
    total = arb(0)
    count = 0
    low_to_high = log_range.exp()
    for (norm_square, delta), multiplicity in sorted(orbits.items()):
        mass_square = (norm_square + 2 * phase * delta + 2 * phase**2) / scale_ratio**2
        if mass_square.is_zero():
            exposure = log_range
            count += multiplicity
        elif proper_time:
            assert mass_square > 0, mass_square
            exposure = (e1(mass_square) - e1(mass_square * low_to_high**2)) / 2
        elif mass_square < 1:
            low_square = (mass_square * low_to_high**2).max(arb(1))
            exposure = log_range - low_square.log() / 2
            count += multiplicity
        else:
            assert mass_square > 1, mass_square
            continue
        total += multiplicity * exposure
    if proper_time:
        tail = (8 * log_range * (-(radius + ball("0.5"))**2 / scale_ratio**2).exp()
                * (1 + arb.pi().sqrt() * scale_ratio)**3
                / (1 - (-(2 * radius + 2) / scale_ratio**2).exp()))
        assert tail < ball("1e-12")
        total += arb(0).union(tail)
    else:
        assert radius + ball("0.5") > scale_ratio
    return total, count


def sample(vectors, orbits, radius, scale_ratio, residue, proper_time):
    mu, h = 10**15, 120
    assert MU_MIN <= mu <= MU_MAX
    mass_unit = arb(mu) / scale_ratio
    log_range = arb(mu // MU0).log()
    epsilon = h / (arb(2).sqrt() * mass_unit)
    # X at 5d, triplet at +2d by reflection. The difference equals 3d modulo Z.
    base = ball(F(-residue, 3))
    phases = (arb(0), base + 5 * epsilon / 3, epsilon, base + 2 * epsilon / 3)
    results = [spectrum_sum(orbits, radius, phase, scale_ratio, log_range, proper_time)
               for phase in phases]
    exposures, counts = zip(*results, strict=True)
    if not proper_time:
        expected = 1 if not residue else (2 if scale_ratio == 1 else 0)
        assert counts == (1, expected, 1, expected), counts
        if residue and scale_ratio == 1:
            for index in (1, 3):
                between(exposures[index], "0.8109302161", "0.8109302163")
    initial = inverse_couplings(CENTERS)
    coefficients = tuple(zip(*vectors, strict=True))
    print(f"mu/M={scale_ratio.mid().str(3, radius=False)} k%3={residue} "
          f"{'proper-time' if proper_time else 'sharp'}")
    print("  S(0,X,D,T) =", tuple(v.mid().str(10, radius=False) for v in exposures))
    for freeze in (False, True):
        running = (*exposures, -log_range if freeze else arb(0), log_range)
        values = tuple(a - dot(tuple(map(ball, b)), running) / (2 * arb.pi())
                       for a, b in zip(initial, coefficients, strict=True))
        projected = dot(Q, values)
        directly = (dot(Q, initial) - 36 * (exposures[0] - exposures[1]
                    - exposures[2] + exposures[3]) / (2 * arb.pi())
                    - (8 * log_range / (2 * arb.pi()) if freeze else 0))
        assert (projected - directly).contains(0)
        assert all(value > 0 for value in values)
        assert projected < -950
        print("  A", "frozen" if freeze else "retained", "=",
              tuple(v.mid().str(10, radius=False) for v in values))
    return exposures


def verify_proton_benchmark():
    width = ball("6.582119569e-25") / (ball("2.4e34") * 31557600)
    mp, pion = ball("0.938272"), ball("0.134977")
    phase_space = mp * (1 - (pion / mp)**2)**2 / (32 * arb.pi())
    limit = (width / phase_space).sqrt() / ball("0.1")
    gauge_factor = ball("0.6")**2 / 2
    unit_overlap_mass = (gauge_factor / limit).sqrt()
    benchmark_overlap = limit * ball(F(2 * 10**30, 9)) / gauge_factor
    light_overlap = limit * ball(F(5 * H_MAX, 3))**2 / gauge_factor
    between(limit, "9.85e-32", "9.86e-32")
    between(unit_overlap_mass, "1.35e15", "1.36e15")
    between(benchmark_overlap, "0.1216", "0.1217")
    between(light_overlap, "2.56e-26", "2.58e-26")
    print("single-operator |A_R C| bound [GeV^-2]:", limit.str(10))


def main():
    ctx.threads, ctx.prec = 1, 192
    verify_sources()
    vectors = beta_vectors()
    verify_global_bound()
    verify_mass_branches()
    radius = 6
    orbits = lattice_orbits(radius)
    assert sum(orbits.values()) == (2 * radius + 1)**4
    for x in (ball("0.1"), arb(1)):
        for residue in (0, 1):
            sharp = sample(vectors, orbits, radius, x, residue, False)
            proper = sample(vectors, orbits, radius, x, residue, True)
            assert not (sharp[2] - proper[2]).contains(0)
    verify_proton_benchmark()


if __name__ == "__main__":
    main()
