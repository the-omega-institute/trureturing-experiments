"""Exact finite certificate for the Haar-averaged 55-word index bound.

Run beside the two public replay inputs. Analytic inequalities are proved
in ch39-averaged-traces-chiral-index.md.
"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import json

ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)


def root(k):
    k %= 8
    return tuple((1 if k < 4 else -1) if i == k % 4 else 0 for i in range(4))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def mul(a, b):
    result = [0] * 4
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            k = i + j
            result[k % 4] += x * y * (1 if k < 4 else -1)
    return tuple(result)


def conjugate(a):
    result = ZERO
    for i, x in enumerate(a):
        result = add(result, tuple(x * y for y in root(-i)))
    return result


def polynomial_mul(a, b):
    result = [ZERO] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] = add(result[i + j], mul(x, y))
    return result


def polynomial_roots(exponents):
    result = [ONE]
    for k in exponents:
        result = polynomial_mul(result, [neg(root(k)), ONE])
    return result


def evaluate(poly, z):
    result = ZERO
    for coefficient in reversed(poly):
        result = add(mul(result, z), coefficient)
    return result


def squared_abs_interval(z):
    """Real elements of Z[zeta_8] have form a + b sqrt(2)."""
    a, b, c, d = mul(z, conjugate(z))
    assert c == 0 and b == -d
    lo, hi = Fraction(1414213, 1000000), Fraction(1414214, 1000000)
    assert lo * lo < 2 < hi * hi
    return min(a + b * lo, a + b * hi), max(a + b * lo, a + b * hi)


def twice_area(path, pairs):
    position = (0,) * 4
    result = [0] * 6
    for step in path:
        for k, (i, j) in enumerate(pairs):
            result[k] += position[i] * step[j] - position[j] * step[i]
        position = add(position, step)
    assert position == (0,) * 4
    return tuple(result)


def certificate():
    directory = Path(__file__).parent
    source = run_path(str(directory / "ch39-five-step-orientation-loop.py"))
    gap = run_path(str(directory / "ch39-yang-mills-flux-lift-gap.py"))["certificate"]()
    frame = source["split_frame"](source["SHORT"], source["LONG"])
    steps, pairs = source["STEPS"], source["PAIRS"]
    assert twice_area(steps, pairs) == (1,) * 6
    for i, j in pairs:
        square = (steps[i], steps[j], neg(steps[i]), neg(steps[j]))
        assert twice_area(square, pairs) == tuple(2 * int(p == (i, j)) for p in pairs)

    anchors = {}
    for line in frame:
        h = sum(line) % 8
        vector = tuple(x % 4 for x in line)
        if h not in anchors:
            anchors[h] = {"count": 0, "square_exponents": vector}
        assert anchors[h]["square_exponents"] == vector
        anchors[h]["count"] += 1
    assert sorted(anchors) == [1, 3, 4, 7]
    assert sorted(v["count"] for v in anchors.values()) == [1, 1, 1, 2]
    assert tuple(sum(line[i] for line in frame) for i in range(6)) == (0,) * 6
    assert sum(map(source["pfaffian"], frame)) == 3

    support = sorted(anchors)
    p = polynomial_roots(support)
    complement = polynomial_roots(k for k in range(8) if k not in support)
    assert polynomial_mul(p, complement) == [neg(ONE)] + [ZERO] * 7 + [ONE]
    assert all(squared_abs_interval(c)[1] <= 1 for c in p + complement)
    # l1 norms of p and complement are at most 5 each.
    lagrange = {}
    for h in support:
        numerator = polynomial_roots(k for k in support if k != h)
        denominator = evaluate(numerator, root(h))
        coefficients_bound = [1, 2, 2, 1] if h == 7 else [1] * 4
        denominator_bound = 3 if h == 7 else 2
        assert sum(coefficients_bound) == 2 * denominator_bound
        assert all(squared_abs_interval(c)[1] <= b * b
                   for c, b in zip(numerator, coefficients_bound))
        assert squared_abs_interval(denominator)[0] > denominator_bound ** 2
        for k in support:
            assert evaluate(numerator, root(k)) == (denominator if k == h else ZERO)
        lagrange[h] = {"numerator": numerator, "denominator": denominator,
                       "numerator_l1_upper": sum(coefficients_bound),
                       "denominator_abs_strict_lower": denominator_bound,
                       "lagrange_l1_strict_upper": 2, "weight_laurent_degree": 3}

    powers = (0, 1, 2, 3, 4, -3, -2, -1)
    assert set(range(-3, 5)) == set(powers)
    assert 7 + 6 * len(powers) == 55
    # Target trace numerators in the exact cyclotomic basis.
    moments = {}
    for k in powers:
        z_moment = ZERO
        for line in frame:
            z_moment = add(z_moment, root(k * sum(line)))
        if k:
            moments[f"P^{k}"] = z_moment
        for i, j in enumerate(pairs):
            mixed = ZERO
            for line in frame:
                mixed = add(mixed, root(k * sum(line) + 2 * line[i]))
            moments[f"P^{k}Q_{j[0]+1}{j[1]+1}"] = mixed
    assert len(moments) == 55

    # Haar product-space derivative sum < 10 sqrt(82/5) < 41.
    assert 100 * Fraction(82, 5) < 41**2
    # For eta <= 10^-11, phase RMS bounds are 25 sqrt(eta), 64 sqrt(eta).
    assert (5 * 5)**2 == 625
    assert 4 * 16 * 4 * (2 * (4 + 4)) == 64**2
    # 2pi < 7 and the flux L1 deviation factor is < 42.
    factor = 7 * 42 * (4 * 25 + 64)
    assert factor == 48216
    eta = Fraction(1, 10**11)
    sqrt_eta_upper = Fraction(1, 300000)
    assert eta < sqrt_eta_upper**2
    harmonic_error_upper = eta + factor * sqrt_eta_upper
    assert 5 * harmonic_error_upper < 1
    assert gap["examples"][2] == {"minimum_competing_energy": 82, "competing_index": -9}
    return {
        "public_input_commit": "d94ab855c99fab8971faa754b5e2d63636e21bea",
        "energy": {"reference": 42, "strict_upper": 82, "sharp_ceiling_witness_index": -9,
                   "uniform_without_fixed_margin": True},
        "measurement": {"words": 55, "normalized_complex_Haar_mean_max_error": str(eta),
                        "maxwell_residual_assumption": None, "line_labels_observed": False},
        "inferred_index": 3,
        "anchors": anchors,
        "target_trace_numerators_zeta_basis": moments,
        "trace_denominator": 5,
        "anchor_polynomial": p,
        "complement_polynomial": complement,
        "polynomial_l1_upper": 5,
        "lagrange_certificates": lagrange,
        "anchor_eighth_power_rms_factor": 25,
        "square_fourth_power_rms_factor": 64,
        "flux_L1_deviation_factor": 42,
        "harmonic_trace_error_sqrt_factor": factor,
        "harmonic_trace_error_strict_upper": str(harmonic_error_upper),
        "five_times_harmonic_error_strict_upper": str(5 * harmonic_error_upper),
        "integer_gap_replay": gap,
        "analytic_evidence": "written proof: Stokes, Haar translation, Poincare, Rellich and Sobolev chain rule; finite replay checks constants, roots, polynomials and integer gap",
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
