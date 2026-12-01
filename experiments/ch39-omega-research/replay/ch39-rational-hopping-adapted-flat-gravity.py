#!/usr/bin/env python3
"""Rational gap and curvature bounds for the nine-band Moser construction."""

import argparse
import json
from fractions import Fraction as Q
from itertools import product


SEED_COMMIT = "0dd210e5012676f45aa00fcbf673c289b21a446b"


def certify(derivative_bound, error, derivative_error):
    """All inputs are uniform operator-norm upper bounds in period-one coordinates."""
    if min(derivative_bound, error, derivative_error) < 0:
        raise ValueError("norm bounds must be nonnegative")

    gap = 1 - 2 * error
    if error > Q(1, 4):
        return {"accepted": False, "reason": "resolvent_bound_outside_range"}

    projector_error = 4 * error
    projector_derivative_error = 8 * derivative_error + 24 * derivative_bound * error
    curvature_error = (
        4 * projector_error * derivative_bound**2
        + 4 * derivative_bound * projector_derivative_error
        + 2 * projector_derivative_error**2
    )
    normalized_error = curvature_error / 6  # 6 < 2*pi.
    pfaffian_lower = 3 - 4 * normalized_error - 3 * normalized_error**2
    return {
        "accepted": curvature_error < 3,
        "gap_lower_bound": str(gap),
        "projector_error_upper_bound": str(projector_error),
        "projector_derivative_error_upper_bound": str(projector_derivative_error),
        "curvature_component_error_upper_bound": str(curvature_error),
        "normalized_pfaffian_lower_bound": str(pfaffian_lower),
    }


def fourier_error_budget(coefficients):
    """Bound a finite Hermitian difference keyed by (mode, row, column).

    Each coefficient is a pair of Fractions for the real and imaginary parts.
    The period-one basis is exp(2*pi*i*mode.dot(x)).
    """
    bounds_by_row = {}
    for (mode, row, column), (real, imag) in coefficients.items():
        reverse = (tuple(-part for part in mode), column, row)
        if coefficients.get(reverse, (0, 0)) != (real, -imag):
            raise ValueError("Fourier coefficients must satisfy E[-m] = E[m]*")

        bounds = bounds_by_row.setdefault(row, [Q(0)] * 5)
        magnitude_upper = abs(real) + abs(imag)
        bounds[0] += magnitude_upper
        for axis, index in enumerate(mode, 1):
            bounds[axis] += 8 * abs(index) * magnitude_upper

    return (
        max((bounds[0] for bounds in bounds_by_row.values()), default=Q(0)),
        max((max(bounds[1:]) for bounds in bounds_by_row.values()), default=Q(0)),
    )


def replay():
    # The seed uses one shared amplitude and a switch of width 1/10.
    # Its analytic derivative bounds are derived in the accompanying proof.
    switch_derivative = 2 * 10 * 8
    position_derivative = switch_derivative + 3
    phase_derivative = 8 * 3 * 2
    derivative_bound = Q(2 * max(position_derivative, phase_derivative))
    assert derivative_bound == 326

    error = 1 / (64 * (1 + derivative_bound)**2)
    derivative_error = 1 / (64 * (1 + derivative_bound))
    budget = certify(derivative_bound, error, derivative_error)
    assert budget["accepted"] and Q(budget["gap_lower_bound"]) >= Q(1, 2)
    assert Q(budget["curvature_component_error_upper_bound"]) <= Q(11, 4)

    # This exact Fourier perturbation fits in half the budget. It can be
    # added to any certified finite approximant that uses the other half.
    mode = (2, 0, 0, 0)
    coefficients = {
        (mode, 0, 1): (error / 4, error / 4),
        (tuple(-part for part in mode), 1, 0): (error / 4, -error / 4),
    }
    extra_error, extra_derivative = fourier_error_budget(coefficients)
    assert extra_error == error / 2
    assert extra_derivative == 8 * error < derivative_error / 2
    assert certify(derivative_bound, error / 2 + extra_error,
                   derivative_error / 2 + extra_derivative)["accepted"]
    try:
        fourier_error_budget({(mode, 0, 1): coefficients[(mode, 0, 1)]})
    except ValueError:
        nonhermitian_rejected = True
    else:
        raise AssertionError("a missing adjoint hopping was accepted")

    curvature_boundary = certify(Q(1, 4), Q(0), Q(1, 8))
    assert curvature_boundary["curvature_component_error_upper_bound"] == "3"
    assert not curvature_boundary["accepted"]
    assert certify(Q(0), Q(1, 4), Q(0))["gap_lower_bound"] == "1/2"
    assert certify(Q(0), Q(257, 1024), Q(0))["reason"] == "resolvent_bound_outside_range"

    half = Q(1, 2)
    # The Pfaffian is affine in each component separately, so its minimum
    # on this box is at a vertex. The proof also gives a direct lower bound.
    pfaffians = [
        (1 + a) * (3 + f) - b * e + c * d
        for a, b, c, d, e, f in product((-half, half), repeat=6)
    ]
    assert min(pfaffians) == Q(3, 4)
    assert min(pfaffians) >= 3 - 4 * half - 3 * half**2 == Q(1, 4)

    coframe_lengths = (1, 1, 1, 3)
    periods = (1, 0, 0, 0, 0, 3)
    first = Q(periods[0], coframe_lengths[0] * coframe_lengths[1])
    second = Q(periods[5], coframe_lengths[2] * coframe_lengths[3])
    chern_square = 2 * periods[0] * periods[5]
    assert first == second == 1 and chern_square == 6
    return {
        "seed_commit": SEED_COMMIT,
        "proof_scope": "rational bounds and seed normalization; no finite candidate evaluated",
        "band_upper_bound": 9,
        "periods": periods,
        "chern_square": chern_square,
        "dirac_net_index": chern_square // 2,
        "seed_coframe_lengths": coframe_lengths,
        "seed_derivative_upper_bound": str(derivative_bound),
        "allowed_uniform_error": str(error),
        "allowed_uniform_derivative_error": str(derivative_error),
        "certified_budget": budget,
        "finite_perturbation_error": str(extra_error),
        "finite_perturbation_derivative_error": str(extra_derivative),
        "nonhermitian_perturbation_rejected": nonhermitian_rejected,
        "strict_curvature_boundary_rejected": not curvature_boundary["accepted"],
        "pfaffian_box_vertices": len(pfaffians),
        "pfaffian_box_minimum": str(min(pfaffians)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bounds", nargs=3, type=Q, metavar=("M", "E0", "E1"),
                        help="certify supplied uniform norm upper bounds (exact fractions)")
    args = parser.parse_args()
    if args.bounds is None:
        print(json.dumps(replay(), sort_keys=True))
        return 0

    if min(args.bounds) < 0:
        parser.error("norm bounds must be nonnegative")
    result = certify(*args.bounds)
    print(json.dumps(result, sort_keys=True))
    return 0 if result["accepted"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
