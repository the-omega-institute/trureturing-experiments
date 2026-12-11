"""Exact R101 Schur, spherical-moment, and retained-corner checks."""

from fractions import Fraction as Q
from itertools import combinations, product


DELTA = Q(43, 2000)
# Trial ratio, new border square bound, new symmetric norm bound, all /1000.
SCHUR_TRIALS = (
    (450, 302, 95),
    (450, 280, 92),
    (450, 249, 88),
    (500, 213, 83),
    (550, 179, 77),
    (650, 153, 73),
    (700, 137, 70),
    (750, 128, 68),
    (750, 123, 67),
    (750, 120, 67),
    (750, 119, 66),
)


def check_schur_constants():
    drift, alpha, skew, symmetric, defect = map(Q, (".011", ".158", ".735", ".131", ".636"))
    assert (1 - drift)**2 <= 1 - DELTA
    assert alpha > drift and (alpha - drift)**2 >= DELTA
    initial_trial = Q(3, 10)
    beta = DELTA / initial_trial + initial_trial / 4 + 2 * drift
    assert skew > alpha and skew**2 <= 1 - DELTA - 4 * alpha**2 - 2 * beta
    assert symmetric > drift and symmetric < skew
    assert DELTA * (1 - (skew - alpha)**2) <= (symmetric - drift)**2
    assert 1 - (skew - symmetric)**2 <= defect

    border = defect
    margins = []
    for row in SCHUR_TRIALS:
        trial, target, new_symmetric = (Q(n, 1000) for n in row)
        assert trial > 0 and 0 < target < border <= defect < 1
        lhs = 1 - DELTA - symmetric**2 / (1 - border)
        rhs = (1 + trial * (1 - target)) * (
            DELTA * (1 + 1 / trial) / target + (defect - target) / (1 - target)
        )
        margins.append(lhs - rhs)
        assert new_symmetric > drift
        assert DELTA * (DELTA + target) <= (new_symmetric - drift)**2
        border = target
        defect = min(defect, DELTA + 2 * target)
        symmetric = new_symmetric

    assert min(margins) > Q(1, 1000)
    assert defect == DELTA + 2 * border == Q(".2595")
    assert symmetric == Q(".066")
    return drift, defect, symmetric, border, margins


def check_moments():
    axes = range(4)
    # The vectors here omit the common normalization 1/sqrt(2).
    vectors = []
    for i, j in combinations(axes, 2):
        for sign in (-1, 1):
            vectors.append(tuple(1 if k == i else sign if k == j else 0 for k in axes))
    assert len(set(vectors)) == 12
    for i, j in product(axes, repeat=2):
        moment = Q(sum(v[i] * v[j] for v in vectors), 24)
        assert moment == Q(i == j, 4)
    for i, j, k, l in product(axes, repeat=4):
        moment = Q(sum(v[i] * v[j] * v[k] * v[l] for v in vectors), 48)
        pairings = sum((i == j and k == l, i == k and j == l, i == l and j == k))
        assert moment == Q(pairings, 24)
    return len(vectors), len(vectors[0])**2, len(vectors[0])**4


def check_compression(drift, defect, symmetric):
    modulus = Q(".856")
    d0 = 1 - drift
    mu = Q(18, 25)
    assert modulus > 0 and modulus**2 <= 1 - defect - symmetric**2
    first_diagonal = d0**2 + symmetric**2 - mu
    second_diagonal = modulus**2 - mu
    assert first_diagonal > 0 and second_diagonal > 0
    assert first_diagonal * second_diagonal > (symmetric * modulus)**2
    assert d0**2 >= mu * (1 + (symmetric / modulus)**2)

    total_defect = DELTA + defect
    retained = 6 * total_defect / (2 * mu + total_defect)
    bound = 2 + retained
    cutoff = 4 - DELTA
    assert total_defect == Q(281, 1000)
    assert cutoff == Q(7957, 2000) and Q(255, 64) - cutoff == Q(47, 8000)
    assert retained == Q(1686, 1721) and bound == Q(5128, 1721) < 3
    return d0, modulus, mu, total_defect, retained, bound, cutoff


def readback():
    if not __debug__:
        raise SystemExit("Enable Python assertions for R101")
    drift, defect, symmetric, border, margins = check_schur_constants()
    points, second, fourth = check_moments()
    d0, modulus, mu, total_defect, retained, bound, cutoff = check_compression(
        drift, defect, symmetric)
    assert min(margins) == Q(377835473, 345283848000)
    assert border == Q(119, 1000)
    return {
        "lambda4_guard_inclusive": str(cutoff),
        "lambda5_upper": str(bound),
        "strict_floor": "lambda5 > 3 + (3/1000 + 3*s^2) + 43/2000",
        "floor_scope": "ordered leading-five spectrum, sum >= 19003/1000, lambda1 = 4 - s^2",
        "shift": str(DELTA),
        "retained_corner_energy_upper": str(retained),
        "minimum_strict_schur_margin": str(min(margins)),
        "strict_schur_margins": [str(margin) for margin in margins],
        "spherical_points": points,
        "checked_second_moments": second,
        "checked_fourth_moments": fourth,
        "final_border_square_upper": str(border),
        "final_symmetric_norm_upper": str(symmetric),
        "reference_deficit_upper": str(total_defect),
        "svd_reference_minimum": str(d0),
        "polar_modulus_minimum": str(modulus),
        "mixed_form_square_constant": str(mu),
    }


if __name__ == "__main__":
    import json
    print(json.dumps(readback(), sort_keys=True, indent=2, allow_nan=False))
