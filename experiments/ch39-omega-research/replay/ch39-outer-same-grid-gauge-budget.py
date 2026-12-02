#!/usr/bin/env python3
"""Recompute the rational margins for the named same-grid crossing."""

import json
from fractions import Fraction as F
from hashlib import sha256
from math import factorial
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCES = {
    "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py":
        "1eb4217abf64e6b6be38a20cf39a8ce4355d8a4163844f3d20b2d48e8dd4d883",
    "ch39-two-fixed-mass-actual-zeros.py":
        "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
    "ch39-outer-actual-zero-exact-gauge.json":
        "d50f9b739ce9639d077b33c7df8a29b3417e14b66af232e894e89e9dbe940616",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def source(name):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], name)
    return path


def exp_upper(x):
    # Include n=0 through 12 and dominate the tail by a geometric series.
    return (sum(x**n / factorial(n) for n in range(13))
            + x**13 / factorial(13) / (1 - x/14))


def main():
    group = run_path(str(source("ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py")))
    original = run_path(str(source("ch39-two-fixed-mass-actual-zeros.py")))
    data = json.loads(source("ch39-outer-actual-zero-exact-gauge.json").read_bytes())
    dot = group["dot"]
    fields = original["FIELDS"]
    fermions = [group["dirac_group"]((r[:3],)) for r in fields[:5]]
    scalars = []
    for q, weak, color, copies, _ in fields:
        index, casimir = group["invariants"](q, weak, color)
        beta = tuple(F(copies, 3)*v for v in index)
        matrix = tuple(
            tuple(copies*ti*(4*cj + (F(2, 3)*adj if i == j else 0))
                  for j, cj in enumerate(casimir))
            for i, (ti, adj) in enumerate(zip(index, group["ADJOINT"], strict=True))
        )
        scalars.append((beta, matrix))

    def norms(row, sector):
        beta, matrix = sector
        return abs(dot(row, beta)), sum(map(abs, group["project"](row, matrix)))

    # A_i>9, z<1/10, pi>3. Continuous heats: scalar <6/5 and fermion <10^-18.
    require(exp_upper(F(1, 10)) < F(6, 5) and exp_upper(F(14, 5)) < 17,
            "exponential bounds")
    require(sum(F(28)**n / factorial(n) for n in range(61)) > 10**12,
            "the full time horizon is less than 28")
    tail = F(1, 10**18)
    top = tuple(map(F, ("1.7", "1.5", "2")))
    sm = group["SM_BETA"], group["SM_MATRIX"]
    bounds = []
    for row in original["ROWS"]:
        b0, matrix0 = norms(row, sm)
        scalar = [norms(row, r) for r in scalars]
        fermion = [norms(row, r) for r in fermions]
        coupling = sum(b/6 + mat/648 for b, mat in scalar + fermion)
        beta = b0 + F(6, 5)*sum(b for b, _ in scalar) + tail*sum(b for b, _ in fermion)
        matrix = (matrix0 + F(6, 5)*sum(mat for _, mat in scalar)
                  + tail*sum(mat for _, mat in fermion))
        feedback = abs(dot(row, top))*F(6, 5)/864
        lipschitz = matrix/5832 + feedback
        speed = beta/6 + matrix/648 + feedback
        bounds.append((coupling, lipschitz, speed))
    require(all(c < 4 and l < F(3, 50) for c, l, _ in bounds),
            "all projected heat coefficients and Lipschitz bounds")
    z_lipschitz = F(9, 2)*F(6, 5)/72 + sum(map(F, (".85", "2.25", "8")))/486
    require(z_lipschitz < F(1, 10), "top row Lipschitz bound")

    cap = F(3)
    require(bounds[4][2] < cap, "D23 continuous speed")
    witness = data["actual_zeros"]["2852211511"]
    gap_den = data["gap_tick_denominator"]
    rate_den = data["time_and_rate_tick_denominator"]
    tight = witness["isolating_top_box"]
    slope, face = F(17, 20), F(1, 4000)
    require(F(tight["physical_D12_rate_upper_ticks"], rate_den) < -slope
            and F(tight["left_D12_ticks"][0], gap_den) > face
            and F(tight["right_D12_ticks"][1], gap_den) < -face,
            "continuous D12 monotonicity and time faces")
    ends = witness["isolating_top_endpoints"]
    margins = (F(ends["0.86198"]["D23_at_D12_root_ticks"][0], gap_den),
               -F(ends["0.86213"]["D23_at_D12_root_ticks"][1], gap_den))

    eta = F(1, 10**10)
    state = 4 * 10 * (17-1) * eta
    speed_change = 4*eta + F(3, 50)*state
    time_shift = state/slope
    residual = state + cap*time_shift
    require(state < min(face, F(1, 10)) and speed_change < slope, "finite time root")
    require(residual < min(margins), "both finite top endpoint signs")
    print(json.dumps({
        "ordinal": 2852211511,
        "top_input_bracket": ["0.86198", "0.86213"],
        "continuum_root_time_ticks": tight["D12_root_time_ticks"],
        "time_tick_denominator": rate_den,
        "heat_tolerance": str(eta),
        "state_and_gap_error_lt": str(state),
        "D12_velocity_change_lt": str(speed_change),
        "time_shift_lt": str(time_shift),
        "endpoint_residual_change_lt": str(residual),
        "finite_endpoint_signed_margins_gt": [str(m-residual) for m in margins],
        "D12_time_face_magnitude_gt_continuum": str(face),
        "D12_slope_magnitude_gt_continuum": str(slope),
        "D23_velocity_abs_lt_continuum": str(cap),
    }, indent=2))


if __name__ == "__main__":
    main()
