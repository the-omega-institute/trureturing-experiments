#!/usr/bin/env python3
"""Replay the finite spacelike bounds with exact fractions and outward Arb intervals."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
RANK_NINE = "ch39-six-short-pairs-bulk-higgs-gauge-witness"
SOURCE_HASHES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.md":
        "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
    "ch39-relative-dirac-boundary-scheme.md":
        "ec59ddfbf239ba9b8dd63636bb5b1828e6db63cea73ebaf3042648da9229818f",
    f"{RANK_NINE}.md": "f9393dffae835c7181d781a705b412e8d075bc564db2d9bdf49f5abd43b775a4",
    f"{RANK_NINE}.py": "86fc1a905aa5cbab8d205a2c1067e7073b94b05f51d5a0ce8a3b839daf44c74d",
}
Q_MIN, Q_MAX = 10**13, 10**17
H_MAX = 130
PROJECTION = (5, -9, 4)
WIDTHS = tuple(map(F, ("0.000027", "0.00003", "0.0030")))
C = F("0.00818")
HIGGS_BETA = (F(1, 10), F(1, 6), F(0))


def ball(value):
    exact = F(value)
    return arb(exact.numerator) / exact.denominator


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def between(value, lower, upper):
    assert ball(lower) < value < ball(upper), (value, lower, upper)


def scaled_baseline(couplings, beta, t):
    return tuple(8 * arb.pi()**2 / ball(g)**2 - ball(b) * t
                 for g, b in zip(couplings, beta, strict=True))


def check_kernel_constants(q0):
    pi = arb.pi()
    mass = 100_000
    u = ball(F(3, 16))
    interior = ball(F(11, 32)) * ((mass**2 + Q_MIN**2 * u) /
                                  (mass**2 + q0**2 * u)).log()
    coarse = arb(6).sqrt() * H_MAX / (q0 * interior)
    assert coarse < ball("0.026342") and F(2 * H_MAX, mass) < F("0.026342")

    mass = 32_000
    lower = (Q_MIN**2 / (mass**2 + arb(q0**2) / 4)).log() / 2 - ball(F(5, 6))
    fine = 3 * pi * H_MAX / (8 * q0 * lower)
    assert fine < ball(C) and F(2 * H_MAX, mass) < C

    r = ball(F(H_MAX, q0)**2)
    a = arb(1) / 2
    light_scalar = 3 * ((a + 2*r) * (a + 2*r).log() - a*a.log() - 2*r*(2*r).log())
    scalar_moment = F(3, 2) * (F(1, 2) - F(5, 3) + F(8, 4) - F(4, 5))
    assert scalar_moment == F(1, 20)
    assert light_scalar < ball("0.378")
    print("Dirac relative caps, interior then full moment:", coarse.str(15), fine.str(15))
    print("Light scalar deficit cap:", light_scalar.str(15))


def check_spread(center, beta, q0):
    t_min, t_max = ((arb(q) / q0).log() for q in (Q_MIN, Q_MAX))
    corner = tuple(g - width if p > 0 else g + width
                   for g, width, p in zip(center, WIDTHS, PROJECTION, strict=True))
    baseline = scaled_baseline(corner, beta, t_min)
    deficit = -dot(PROJECTION, baseline)
    weak = baseline[1]
    margin = deficit - 6 * ball(C) * weak
    norm = 18 * arb.pi()

    worst_weak_input = center[1] - WIDTHS[1]
    max_weak = 8 * arb.pi()**2 / ball(worst_weak_input)**2 - ball(beta[1]) * t_max
    t_box_max = t_min - deficit / 21
    assert deficit > 138 and max_weak < 297 and 6 * ball(C) * max_weak < 15
    assert 21 + 6 * C * beta[1] > 0 and 9 - 6 * C > 0
    assert margin > ball("124.9735") and margin / norm > ball("2.2100")
    assert margin / (1 - ball(C)) > ball("126.0042")
    print("Max T, min raw deficit, max weak budget:",
          t_box_max.str(15), deficit.str(15), max_weak.str(15))
    print("Min margin, inverse-coupling spread floor:", margin.str(15), (margin / norm).str(15))

    for count, floor in ((1, "1.8061"), (5, "0.1907")):
        assert 21 + 6 * C * beta[1] - (1 - C) * count > 0
        spread = (margin - (1 - ball(C)) * count * t_min) / norm
        assert spread > ball(floor)
        print(f"Spread floor with {count} extra scalar doublets:", spread.str(15))

    # At this corner six extra Higgs doublets can supply the entire deficit.
    # Choose QUD total exposure 1. The 23 equation then determines LE exposure.
    le = 1 + 3 * (baseline[1] - baseline[2]) / 2 - deficit / 4
    common = baseline[2] - ball(F(8, 3))
    assert 0 < deficit < 6 * t_min and 0 < le < t_min and 1 < t_min and common > 0
    correction = tuple(ball(qb) + ball(lb) * le + ball(hb) * deficit
                       for qb, lb, hb in zip((F(22, 15), F(2), F(8, 3)),
                                             (F(6, 5), F(2, 3), F(0)),
                                             HIGGS_BETA, strict=True))
    assert all((b - d - common).contains(0) for b, d in zip(baseline, correction, strict=True))
    print("Six-scalar crossing, total scalar exposure and common A:",
          deficit.str(15), (common / (2 * arb.pi())).str(15))


def dirac_exposure(mass, q, q0, panels=512):
    # On [0,1/2] both u and the nonnegative logarithm increase with x.
    left_sum, right_sum = arb(0), arb(0)
    for index in range(1, panels + 1):
        x = arb(index) / (2 * panels)
        u = x * (1 - x)
        term = u * ((mass**2 + q**2 * u) / (mass**2 + q0**2 * u)).log()
        right_sum += term
        if index < panels:
            left_sum += term
    return (3 * left_sum / panels).union(3 * right_sum / panels)


def check_sharp_and_absolute_examples(center, beta, q0):
    # Equalizing with L exposure alone fixes one scale and one total exposure.
    # In the sharp example the paired E fields are precisely at that scale.
    base_at_zero = scaled_baseline(center, beta, arb(0))
    t = (dot((5, -3, -2), base_at_zero)) / 44
    q = q0 * t.exp()
    baseline = scaled_baseline(center, beta, t)
    exposure = 3 * (baseline[1] - baseline[2]) / 2
    count = 2 * 10**13
    mass_l = q * (-exposure / count).exp()
    between(q, "5.00178e13", "5.00179e13")
    between(exposure, "43.46311401", "43.46311402")
    between(q - mass_l, "108", "110")
    assert q0 < mass_l < q and q - mass_l < H_MAX
    maximum_sharp_weight = (q / (q - H_MAX)).log()
    minimum_count = 16_722_554_552_953
    between(exposure / maximum_sharp_weight, minimum_count - 1, minimum_count)
    sharp = (baseline[0] - ball(F(2, 5)) * exposure,
             baseline[1] - ball(F(2, 3)) * exposure, baseline[2])
    assert all((a - sharp[2]).contains(0) for a in sharp)
    sharp_common = sharp[2] / (2 * arb.pi())
    between(sharp_common, "38.66617", "38.66619")

    smooth_l = dirac_exposure(mass_l, q, q0)
    smooth_e = dirac_exposure(q, q, q0)
    between(smooth_l, "0.09", "0.092")
    between(smooth_e, "0.09", "0.092")
    smooth_weak = (baseline[1] - ball(F(2, 3)) * count * smooth_l) / (2 * arb.pi())
    assert smooth_weak < -arb(10)**11
    print("Sharp crossing Q, L-E mass gap magnitude, common A:",
          q.str(15), (q - mass_l).str(15), sharp_common.str(15))
    print("Sharp minimum count at this Q:", minimum_count)
    print("Same masses, smooth L and E exposures, weak A:",
          smooth_l.str(8), smooth_e.str(8), smooth_weak.str(8))

    # A common local term can turn a negative exact triple into a positive one.
    # An interior derivative bound guarantees a tunable difference for 1000 LE pairs.
    partner_cap = q0 + H_MAX
    lower_slope = 6 * q0 * ball(F(11, 96)) * (
        1 / (partner_cap**2 + arb(q0**2) / 4)
        - 1 / (q0**2 + ball(F(3, 16)) * q**2)
    )
    assert 1000 * H_MAX * lower_slope > exposure
    total_le = 1000 * dirac_exposure(arb(q0), q, q0)
    quark_exposure = total_le - exposure
    assert 0 < quark_exposure < 1000 * t
    negative = sharp_common - ball(F(8, 3)) * quark_exposure / (2 * arb.pi())
    assert negative < 0
    print("Common unshifted A in the local-term example:", negative.str(8))


def main():
    if not __debug__:
        raise SystemExit("Run without Python optimization so every interval check executes.")
    ctx.threads, ctx.prec = 1, 192
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    source = run_path(str(HERE / f"{RANK_NINE}.py"))
    fields, beta, center, q0 = (source[key] for key in ("FIELDS", "SM_B", "COUPLINGS", "MU0"))
    indices = [(F(y*y*weak*color, 60), F(color, 2) * (weak == 2), F(weak, 2) * (color == 3))
               for _, y, _, weak, color in fields]
    dirac_beta = [tuple(F(4, 3) * index for index in record) for record in indices]
    assert tuple(-dot(PROJECTION, b) for b in dirac_beta) == (12, -8, -4, 4, -4)
    assert tuple(b[1] for b in dirac_beta) == (2, 0, 0, F(2, 3), 0)
    assert tuple(sum(column[:3]) for column in zip(*dirac_beta)) == (F(22, 15), 2, F(8, 3))
    assert tuple(sum(column[3:]) for column in zip(*dirac_beta)) == (F(6, 5), F(2, 3), 0)
    assert sum(PROJECTION) == 0 and dot(PROJECTION, beta) == 21
    assert dot(PROJECTION, HIGGS_BETA) == -1 and q0 == 1000
    check_kernel_constants(q0)
    check_spread(center, beta, q0)
    check_sharp_and_absolute_examples(center, beta, q0)


if __name__ == "__main__":
    main()
