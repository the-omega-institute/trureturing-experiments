"""Exact finite cyclic clock certificate for one fixed angular square."""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path
from urllib.request import urlopen

SOURCE_COMMIT = "dddd962e13793d2321c3d68979c9350863ba709d"
SOURCE_PATH = (
    "experiments/ch39-omega-research/standalone/"
    "ch39-cubic-absolute-gauge-masses/certificate.json"
)
SOURCE_SHA256 = "10394de7bdab5a10d8334c6cf0feb59eca9f57c3fa366bf495bd76560a59c031"
SOURCE_URL = (
    "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/"
    f"{SOURCE_COMMIT}/{SOURCE_PATH}"
)
CENTER = ("2.4518431564591534616914", "-0.2594291257594691488139")
HALFWIDTH = Fraction("4e-19")
F, L = 10**47, 10**28
WITNESS = (4779106014302, 1864916885671, -197326552471)
U = [
    [3047342534077, -1189143017798, 125823029380],
    [-2036362014968, 794635209114, -84080222283],
    [1731763480225, -675773867873, 71503523091],
]
PI_BITS = 256
ERROR_BITS = 128
ATAN_TERMS = 64


def floor(value):
    return value.numerator // value.denominator


def ceil(value):
    return -floor(-value)


def dyadic_ticks(lo, hi, bits):
    assert lo <= hi
    return [floor(lo * 2**bits), ceil(hi * 2**bits)]


def atan_bounds(q):
    # Consecutive partial sums of the decreasing alternating arctan series.
    partial = sum(
        (Fraction((-1)**j, (2*j+1)*q**(2*j+1))
         for j in range(ATAN_TERMS)),
        Fraction(0),
    )
    next_partial = partial + Fraction(
        (-1)**ATAN_TERMS, (2*ATAN_TERMS+1)*q**(2*ATAN_TERMS+1)
    )
    return min(partial, next_partial), max(partial, next_partial)


def pi_bounds():
    lo5, hi5 = atan_bounds(5)
    lo239, hi239 = atan_bounds(239)
    # Machin's identity: pi = 16 atan(1/5) - 4 atan(1/239).
    ticks = dyadic_ticks(16*lo5-4*hi239, 16*hi5-4*lo239, PI_BITS)
    lo, hi = (Fraction(t, 2**PI_BITS) for t in ticks)
    assert 3 < lo < hi < 4
    assert ticks[1] - ticks[0] == 1
    return lo, hi, ticks


def cross(v, w):
    return [
        v[1]*w[2] - v[2]*w[1],
        v[2]*w[0] - v[0]*w[2],
        v[0]*w[1] - v[1]*w[0],
    ]


def dot(v, w):
    return sum(x*y for x, y in zip(v, w, strict=True))


def determinant(rows):
    return dot(rows[0], cross(rows[1], rows[2]))


def fixed_floor(center, pi):
    endpoints = sorted(F*center/(2*p) for p in pi)
    low, high = map(floor, endpoints)
    assert low == high
    return low


def error_interval(n, numerator, center, pi):
    endpoints = sorted(2*p*Fraction(numerator, n)-center for p in pi)
    ticks = dyadic_ticks(*endpoints, ERROR_BITS)
    return ticks, tuple(Fraction(t, 2**ERROR_BITS) for t in ticks)


def absolute_interval(interval):
    lo, hi = interval
    return (max(Fraction(0), lo, -hi), max(abs(lo), abs(hi)))


def load_source(path):
    if path is None:
        with urlopen(SOURCE_URL, timeout=30) as response:
            raw = response.read()
    else:
        raw = path.read_bytes()
    assert sha256(raw).hexdigest() == SOURCE_SHA256
    return json.loads(raw)


def gauge_checks(source, pi):
    # Independently compare pinned outward bounds with their strict thresholds.
    # These comparisons inherit the upstream interval calculations.
    assert source["root_center_decimal"] == list(CENTER)
    assert Fraction(source["actual_clock_square_half_width_radian"]) == HALFWIDTH
    assert source["actual_height_floor"] == 100000
    assert source["actual_fixed_unit_GeV"] == 74360441291582
    tolerance = Fraction(source["actual_tolerance_2pi_A"])
    assert tolerance == Fraction("1e-6")
    assert source["original_unification_questions_solved"] == 0

    residuals = [
        *source["actual_component_residuals_2pi_A_ticks_1e-12"],
        *source["actual_L_W_residuals_2pi_A_ticks_1e-12"],
        source["actual_common_residual_2pi_A_ticks_1e-12"],
    ]
    upper = [max(abs(int(t)) for t in bounds) for bounds in residuals]
    margins = [tolerance - Fraction(t, 10**12) for t in upper]
    assert all(m > 0 for m in margins)

    mass_lower = min(int(pair[0]) for row in source["actual_masses_GeV"] for pair in row)
    ratio_upper = max(
        int(pair[1]) for row in source["actual_mass_over_v_ticks_1e-6"] for pair in row
    )
    assert mass_lower > 1000
    squared_ratio_margin = 4*pi[0] - Fraction(ratio_upper, 10**6)**2
    assert squared_ratio_margin > 0

    # Arithmetic check of the printed Banach certificate at the limiting root.
    rho = Fraction(source["root_half_width_radian"])
    assert rho == Fraction("1e-21")
    contraction_margins = []
    for bounds, correction in zip(
        source["contraction_upper_bounds_ticks_1e-17"],
        source["preconditioned_center_correction_ticks_1e-26"],
        strict=True,
    ):
        q = Fraction(max(abs(int(t)) for t in bounds), 10**17)
        error = Fraction(max(abs(int(t)) for t in correction), 10**26)
        margin = rho - (error + rho*q)
        assert 0 <= q < 1 and margin > 0
        contraction_margins.append(margin)
    for center, ticks in zip(CENTER, source["root_radian_outward_ticks_1e-23"], strict=True):
        lo, hi = (Fraction(int(t), 10**23) for t in ticks)
        assert Fraction(center)-HALFWIDTH < lo <= hi < Fraction(center)+HALFWIDTH

    density_lower = HALFWIDTH**2/pi[1]**2
    assert density_lower > Fraction(source["actual_lower_natural_density_strict_bound"])
    return {
        "source_commit": SOURCE_COMMIT,
        "source_path": SOURCE_PATH,
        "source_sha256": SOURCE_SHA256,
        "actual_height_floor": source["actual_height_floor"],
        "actual_fixed_unit_GeV": source["actual_fixed_unit_GeV"],
        "residual_order": ["GUT_U1", "SU2", "SU3", "L", "W", "common"],
        "residual_absolute_upper_ticks_1e-12": upper,
        "residual_margin_lower_ticks_1e-12": [int(m*10**12) for m in margins],
        "minimum_mass_lower_GeV": mass_lower,
        "minimum_mass_margin_GeV": mass_lower-1000,
        "maximum_mass_over_v_upper_ticks_1e-6": ratio_upper,
        "squared_mass_ratio_margin_lower_ticks_2^-128": floor(squared_ratio_margin*2**ERROR_BITS),
        "root_contraction_margin_lower_ticks_2^-128": [
            floor(m*2**ERROR_BITS) for m in contraction_margins
        ],
        "density_strict_lower_bound": source["actual_lower_natural_density_strict_bound"],
    }


def certify(source):
    pi_lo, pi_hi, pi_ticks = pi_bounds()
    pi = (pi_lo, pi_hi)
    centers = tuple(map(Fraction, CENTER))
    A, B = (fixed_floor(center, pi) for center in centers)
    assert determinant(U) == 1
    reduced = [[u*L, u*A+v*F, u*B+w*F] for u, v, w in U]
    det = determinant(reduced)
    assert det == L*F**2
    inverse_numerators = [
        cross(reduced[1], reduced[2]),
        cross(reduced[2], reduced[0]),
        cross(reduced[0], reduced[1]),
    ]
    # These are columns of det(R) R^{-1}.
    for i, column in enumerate(inverse_numerators):
        assert [dot(row, column) for row in reduced] == [
            det if i == j else 0 for j in range(3)
        ]
    nmax = WITNESS[0]
    residual_bound = nmax*(F*HALFWIDTH/(2*pi_lo)+1)
    enclosing_box = [nmax*L, residual_bound, residual_bound]
    bounds = [
        dot([abs(x) for x in column], enclosing_box)/det
        for column in inverse_numerators
    ]
    bounds_ticks = [ceil(bound*2**ERROR_BITS) for bound in bounds]
    assert all(0 <= tick < 2*2**ERROR_BITS for tick in bounds_ticks)
    assert all(Fraction(tick, 2**ERROR_BITS) < Fraction(limit)
               for tick, limit in zip(bounds_ticks, ("1.585", "1.130", "1.232"), strict=True))

    checked, hits = [], []
    for coeff in product((-1, 0, 1), repeat=3):
        n, neg_k, neg_l = [dot(coeff, col) for col in zip(*U, strict=True)]
        k, l = -neg_k, -neg_l
        entry = {"coefficients": list(coeff), "N": n, "k": k, "l": l}
        if not 0 < n <= nmax:
            entry["classification"] = "outside_order_range"
        else:
            errors = [
                error_interval(n, numerator, center, pi)
                for numerator, center in zip((k, l), centers, strict=True)
            ]
            abs_errors = [absolute_interval(interval) for _, interval in errors]
            margin_lo = HALFWIDTH-max(hi for _, hi in abs_errors)
            margin_hi = HALFWIDTH-max(lo for lo, _ in abs_errors)
            margin_ticks = dyadic_ticks(margin_lo, margin_hi, ERROR_BITS)
            entry["signed_error_ticks_2^-128"] = [ticks for ticks, _ in errors]
            entry["square_margin_ticks_2^-128"] = margin_ticks
            if margin_ticks[0] > 0:
                entry["classification"] = "inside"
                hits.append((n, k, l))
            else:
                assert margin_ticks[1] < 0, "Unresolved square boundary"
                entry["classification"] = "outside_square"
        checked.append(entry)
    assert len(checked) == 27
    assert sum(0 < row["N"] <= nmax for row in checked) == 11
    assert hits == [WITNESS]
    assert gcd(*WITNESS) == 1
    witness = next(row for row in checked if row["classification"] == "inside")
    # Even rounding the phases to nearest 2^-128-radian ticks preserves acceptance.
    margin_lower = Fraction(witness["square_margin_ticks_2^-128"][0], 2**ERROR_BITS)
    assert margin_lower > Fraction("5.7e-21") > Fraction(1, 2**ERROR_BITS)

    return {
        "evidence": "exact rational written proof; gauge implication inherits pinned interval certificate",
        "center_radian": list(CENTER),
        "halfwidth_radian": "4e-19",
        "machin_atan_terms": ATAN_TERMS,
        "pi_ticks_2^-256": pi_ticks,
        "F": F,
        "L": L,
        "A": A,
        "B": B,
        "unimodular_matrix": U,
        "det_U": determinant(U),
        "reduced_basis_rows": reduced,
        "det_reduced_basis": det,
        "enclosing_box_upper_ticks_1": [ceil(x) for x in enclosing_box],
        "coefficient_absolute_upper_ticks_2^-128": bounds_ticks,
        "candidates": checked,
        "minimum": {"N": WITNESS[0], "k": WITNESS[1], "l": WITNESS[2],
                    "common_order_gcd": gcd(*WITNESS)},
        "gauge_certificate_checks": gauge_checks(source, pi),
        "original_unification_questions_solved": 0,
        "scope": "specified closed square only; no actual zero ordinal or physical period selected",
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-certificate", type=Path, help="offline pinned upstream JSON")
    args = parser.parse_args()
    print(json.dumps(certify(load_source(args.source_certificate)), indent=2))


if __name__ == "__main__":
    main()
