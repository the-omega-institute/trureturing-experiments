"""Verify one-loop coefficient signs and native shell heat traces at actual zeta ordinates."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
import json
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_spin_coefficients():
    # Euclidean gamma_j = sigma_1 tensor sigma_j, gamma_4 = sigma_2 tensor I.
    # The sign from an ordered Clifford word is the parity of its inversions.
    def spin_trace(*indices):
        if any(indices.count(i) % 2 for i in range(4)):
            return 0
        inversions = sum(a > b for j, a in enumerate(indices) for b in indices[j + 1:])
        return 4 * (-1)**inversions

    for i, j in permutations(range(4), 2):
        require(spin_trace(i, j) == 0 and spin_trace(i, j, i, j) == -4, "Clifford square")
        require(spin_trace(i, j, j, i) == 4, "Clifford reversed square")
    require(spin_trace(0, 1, 2, 3) == 0, "four distinct Clifford factors")

    # Set q=1, F_12=1, so F_mn F^mn=2. The spin curvature is
    # (1/4) R_mnab gamma_a gamma_b. A single sectional component R_1212=1
    # has |Riem|^2=4 and tr Omega_spin^2=-2.
    dirac_e_gauge_squared_over_f2 = -Q(spin_trace(0, 1, 0, 1), 2)
    dirac_spin_curvature_over_riem2 = Q(2 * spin_trace(0, 1, 0, 1), 16)
    require(dirac_spin_curvature_over_riem2 == -Q(1, 2), "spin connection normalization")
    scalar_gauge = -Q(1, 12)
    dirac_gauge = dirac_e_gauge_squared_over_f2 / 2 - Q(4, 12)
    require(dirac_gauge == Q(2, 3), "Dirac gauge coefficient")
    signed_gauge = -2 * scalar_gauge + dirac_gauge / 2
    # Independent constant-field Landau heat factor 2*x*tanh(x/2) starts at x^2.
    require(2 * signed_gauge == 2 * Q(1, 2), "constant-field heat coefficient")

    cases = {}
    for name, xi in (("minimal", Q(0)), ("conformal", Q(1, 6)), ("zero_Einstein", Q(1, 4))):
        k = 2 * (Q(1, 6) - xi) + Q(1, 6)
        scalar_a4 = [5 - 60 * xi + 180 * xi**2, -2, 2, 12 - 60 * xi]
        dirac_a4 = [5, -8, 8 + 30 * dirac_spin_curvature_over_riem2, -12]
        signed_a4 = [(-2 * s + Q(d, 2)) / 360 for s, d in zip(scalar_a4, dirac_a4)]
        cases[name] = {"K": str(k), "signed_a4_R2_Ric2_Riem2_DeltaR": list(map(str, signed_a4))}
    require([case["K"] for case in cases.values()] == ["1/2", "1/6", "0"], "Einstein signs")
    require(cases["minimal"]["signed_a4_R2_Ric2_Riem2_DeltaR"] ==
            ["-1/48", "0", "-1/48", "-1/12"], "minimal a4")
    require(-2 * 1 + Q(1, 2) * 4 == 0, "flat cancellation at each mass")
    require(-2 * Q(1, 2) + Q(1, 4) * 4 == 0, "Majorana and two real scalars")
    inherited_bare_bound_over_pi = Q(2, 18) / (Q(1, 3) + Q(1, 2))**2
    require(inherited_bare_bound_over_pi == Q(4, 25), "inherited bare bound")
    return {
        "flat_coefficient": 0,
        "matter_F2_coefficient_over_q2": str(signed_gauge),
        "same_measure_C1_inherited_bare_bound_over_pi": str(inherited_bare_bound_over_pi),
        "curvature_couplings": cases,
    }


def actual_height(n):
    zero = acb.zeta_zero(n)
    scale = 2**100
    height = zero.imag
    ticks = (
        int((scale * height).lower().floor().fmpz()) - 1,
        int((scale * height).upper().ceil().fmpz()) + 1,
    )
    lo, hi = (arb(tick) / scale for tick in ticks)
    counts = tuple(int(t.zeta_nzeros().unique_fmpz()) for t in (lo, hi))
    require(zero.real == arb(1) / 2 and lo < height < hi, f"zero enclosure {n}")
    require(counts == (n - 1, n), f"whole critical-strip counts for {n}")
    return height, list(ticks)


def clocked_shell(sites, edges, height):
    kept = [i for i, site in enumerate(sites) if site != (17, 17, 17)]
    degree = [sum((i, j) in edges for j in range(len(sites))) for i in kept]
    matrix = acb_mat(len(kept), len(kept))
    theta_244, theta_724, theta_804 = ((1 - arb(d) / 1734).acos() for d in (244, 724, 804))
    angle_724, angle_804 = theta_724 - theta_244, theta_804 - theta_244
    for row, i in enumerate(kept):
        matrix[row, row] = degree[row]
        for col in range(row):
            edge = edges.get((kept[col], i))
            if edge:
                first, second, (x, y) = edge
                transport = acb(x, arb(3).sqrt() * y) / arb(x*x + 3*y*y).sqrt()
                angle = first * angle_724 + second * angle_804
                value = -transport * acb(0, height * angle).exp()
                matrix[col, row], matrix[row, col] = value, value.conjugate()
    require(len(kept) == 18 and len(edges) == 270 and max(degree) <= 18, "native graph")
    pole = sites.index((17, 17, 17))
    require(all((pole, i) in edges for i in kept), "all grounding edges exist")
    return matrix


def trace_heat(matrix, time, degree=44):
    # 1 <= H <= 35 by grounding and the row-sum bound: d + (d-1) <= 35.
    # time includes the common mass-squared multiplier. Taylor's remainder
    # per eigenvalue is bounded by x**(degree+1)/(degree+1)! at x >= 0.
    n = matrix.nrows()
    z = matrix * (-time)
    term = z
    total = arb(n)
    for k in range(1, degree + 1):
        trace = sum(term[i, i] for i in range(n))
        require(trace.imag.contains(0), "Hermitian power has real trace")
        total += trace.real
        if k < degree:
            term = term * z / (k + 1)
    error = n * (35 * time)**(degree + 1) / factorial(degree + 1)
    result = total + arb(0, error.upper())
    require(result > 0 and result < n, "strictly positive massive heat trace")
    return result


def decimal_bounds(value, places=12):
    scaled = value * 10**places
    return [int(scaled.lower().floor().fmpz()), int(scaled.upper().ceil().fmpz())]


def certificate():
    signed = check_spin_coefficients()
    shell_file = HERE / "ch39-shell-clock-holonomy.py"
    shell_digest = sha256(shell_file.read_bytes()).hexdigest()
    require(shell_digest == "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84",
            "fixed shell source hash")
    shell = run_path(str(shell_file))
    sites, edges, _ = shell["build"]()
    ctx.prec = 256
    observations = {}
    intervals = []
    for n in (1, 35, 36):
        height, ticks = actual_height(n)
        matrix = clocked_shell(sites, edges, height)
        h1, h2 = (trace_heat(matrix, arb(t) / 16) for t in (1, 2))
        intervals.append(h1)
        i0, i1 = (h1 + h2) / 2, (h1 + h2 / 2) / 2
        observations[str(n)] = {
            "height_ticks_over_2^100": ticks,
            "h_at_dimensionless_times_1_and_2": [decimal_bounds(h1), decimal_bounds(h2)],
            "16pi2_K_over_M2_minimal": decimal_bounds(i1 / 2),
            "16pi2_inverse_g2_at_q1": decimal_bounds(2 * i0),
            "V_at_both_nodes_exact": [0, 0],
        }
    require(all(not a.overlaps(b) for a, b in permutations(intervals, 2)), "distinct native heat readouts")
    return {
        "source_sha256": {shell_file.name: shell_digest},
        "heat_interval_denominator": 10**12,
        "cutoff": {"times": [1, 2], "weights": ["1/2", "1/2"], "mass_squared_over_M2": "1/16"},
        "normalized_coefficients": signed,
        "actual_zeros": observations,
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
