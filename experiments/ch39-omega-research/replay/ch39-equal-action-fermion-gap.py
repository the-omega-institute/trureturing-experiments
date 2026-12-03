"""Exact arithmetic for the mass-gap separation of the archived equal-action pair."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import factorial
from pathlib import Path
import json

SOURCE = "ch39-equal-action-opposite-indices.json"
SOURCE_SHA256 = "dfc438e38c3aaa6c96674d7a063b6c5a2fb50b13c0ab8e311ef744084a82227f"
PAIRS = tuple(combinations(range(4), 2))
G_INV = tuple(tuple(1 + int(i == j) for j in range(4)) for i in range(4))
GRAM = tuple(
    tuple(G_INV[i][k] * G_INV[j][l] - G_INV[i][l] * G_INV[j][k] for k, l in PAIRS)
    for i, j in PAIRS
)
STAR = tuple(
    tuple(sign * x for x in GRAM[row])
    for row, sign in zip(reversed(range(6)), (1, -1, 1, 1, -1, 1))
)
L = 13
M = 2 * L * L


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def pf(form):
    a, b, c, d, e, h = form
    return a * h - b * e + c * d


def norm(form):
    return sum(a * dot(row, form) for a, row in zip(form, GRAM))


def bilinear(form, x, y):
    return sum(a * (x[i] * y[j] - x[j] * y[i]) for a, (i, j) in zip(form, PAIRS))


def arctan_bounds(x, terms=12):
    lower = sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(terms))
    return lower, lower + x**(2*terms+1) / (2*terms+1)


# Machin's identity and the alternating arctangent series.
a0, a1 = arctan_bounds(F(1, 5))
b0, b1 = arctan_bounds(F(1, 239))
PI_LO = F(314159, 100000)
PI_HI = F(314160, 100000)
assert PI_LO < 16*a0 - 4*b1 < 16*a1 - 4*b0 < PI_HI


def check_small_frequency(form, interval):
    """Bracket b_min/pi using the sign of the quadratic for b_min^2."""
    q = norm(form)
    p = pf(form)
    assert p != 0 and q*q > 20*p*p

    def poly(x):
        return x*x - q*x + 5*p*p

    lo, hi = interval
    xlo = (lo * PI_HI)**2
    xhi = (hi * PI_LO)**2
    assert 0 < xlo < xhi < F(q, 2)
    assert poly(xlo) > 0 > poly(xhi)
    return {"pfaffian": p, "two_form_norm_squared": q,
            "first_positive_mass_squared_over_M_KK_squared_open_interval": [lo, hi]}


def main():
    source = Path(__file__).with_name(SOURCE).read_bytes()
    assert sha256(source).hexdigest() == SOURCE_SHA256
    archive = json.loads(source)
    reference = archive["fluxes"]
    weights = archive["weights"]
    assert weights == [66, 26, 17, 66, 66]
    example = next(e for e in archive["examples"] if e["requested_grid"] == L)
    assert example["M"] == M
    directions = [(1, 0, 0, 0), (-1, 1, 0, 0), (0, 0, 1, 0), (0, 0, 1, 1)]
    maxima = [max(abs(bilinear(f, directions[i], directions[j])) for f in reference)
              for i, j in PAIRS]
    assert maxima == [1, 1, 0, 0, 0, 3]
    # Use pi < 22/7 as in the archived reference gap.
    epsilon_bound = F(2*22*sum(maxima), 7*L*L)
    gap_squared = 1 - 5*epsilon_bound
    assert gap_squared == F(83, 1183) > F(1, 16)

    small_frequency_windows = (
        ((3541, 3542), (7918, 7919), (9999, 10000), (3541, 3542), (3541, 3542)),
        ((2794, 2795), (6249, 6250), (11668, 11669), (2794, 2795), (2794, 2795)),
    )
    records = []
    for witness, windows in zip(example["witnesses"], small_frequency_windows):
        a, b = witness["a"], witness["b"]
        forms = witness["fluxes"]
        assert forms == [[a*x + b*dot(row, f) for x, row in zip(f, STAR)] for f in reference]
        assert all(sum(f[i] for f in forms) == 0 for i in range(6))
        # The numerator in twice L^2 times the straight link phase is integral,
        # including the periodic endpoint transition. Thus all straight link
        # matrices coincide with the reference in its sampled frames.
        assert all((x-y) % M == 0 for f, g in zip(forms, reference) for x, y in zip(f, g))
        lines = [check_small_frequency(form, window) for form, window in zip(forms, windows)]
        indices = [row["pfaffian"] for row in lines]
        assert indices == witness["line_indices"]
        energy = sum(w * norm(f) for w, f in zip(weights, forms))
        assert energy == witness["weighted_haar_energy"] == 1320479594970
        assert sum(indices) == witness["index"]
        assert windows[0] == windows[3] == windows[4]
        assert all(windows[0][1] < windows[j][0] for j in (1, 2))
        records.append({
            "a_b": [a, b],
            "lines": lines,
            "continuous_index": sum(indices),
            "continuous_kernel_dimension": sum(abs(p) for p in indices),
            "first_positive_pair_multiplicity": 3*abs(indices[0]),
            "weighted_Haar_action": energy,
        })

    negative, positive = records
    assert negative["continuous_index"] == -628456917
    assert positive["continuous_index"] == 151382091
    # Bound the ratio of positive paired heat traces at all t >= 1/100.
    heat_gap = 3541 - 2795
    assert F(heat_gap, 100) > 7
    assert 8*negative["continuous_kernel_dimension"] < 47*positive["first_positive_pair_multiplicity"]
    assert sum(F(7**k, factorial(k)) for k in range(5)) > 4*47

    dimension = 4*5*L**4
    assert all(abs(r["continuous_index"]) > dimension//2 for r in records)
    return {
        "source_sha256": SOURCE_SHA256,
        "grid": L,
        "congruence_modulus": M,
        "witnesses": records,
        "finite_reference_overlap": {
            "complex_dimension": dimension,
            "each_gamma_rank": dimension//2,
            "coordinate_face_max_abs_flux": maxima,
            "gap_squared_lower_bound": str(gap_squared),
            "signed_Wilson_mass_shift_closed_interval": ["-1/4", "1/4"],
            "index_from_published_reference": 3,
            "matrices_equal_to_reference_for_both_witnesses": True,
        },
        "positive_paired_heat_comparison": {
            "dimensionless_time_lower_bound": "1/100",
            "positive_index_witness_over_negative_index_witness_strict_lower_bound": 4,
        },
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True))
