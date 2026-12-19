#!/usr/bin/env python3
"""Replay the exact R119 continuation of the fixed R115 final-24 policy."""
import argparse
import hashlib
import json
import sys
from contextlib import redirect_stdout
from fractions import Fraction as F
from math import comb
from pathlib import Path
from runpy import run_path

REPLAY = Path(__file__).resolve().parent
CAPTURES = REPLAY / "phase-r119-curvature-captures"
SOURCE = REPLAY / "flat-product-phase-switched-policy.cpp"
SHOTS, Q = 279, 2**30
D, U = 10**12, 10**14
TARGET = F(1, 20)
A, B = 49_224_000, 4_999_993_124_419
T = F(1, 20_000)


def checked(path, digest):
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == digest, path
    return data


def native_sources():
    source = checked(SOURCE, "3f2b6bc9ac4c8db896b304ccd1be84ff2d4273a2b528b12eb160bff26c0b9493").decode()
    # Omit storage of the unused action table and the oriented risk phase.
    # Geometry, posterior, row rounding and the planner recurrence are unchanged.
    nominal = source.replace("std::vector<std::vector<uint8_t>> plan(", "void plan(")
    nominal = nominal.replace("    std::vector<std::vector<uint8_t>> actions(H+1, std::vector<uint8_t>(n));\n", "")
    nominal = nominal.replace("            const int choice=it-candidates.begin();\n            actions[h][i]=choice;\n", "")
    nominal = nominal.replace("    return actions;\n", "")
    nominal = nominal[:nominal.index("std::vector<uint32_t> orient")] + '''int main() {
    const Geometry g({14,14,14,14,5,14});
    const Planner model(g.cap,0,0);
    std::cout << "nominal_planning_states=" << g.reps.size() << std::endl;
    plan(g,model);
}
'''
    # Diagnostic alternative changes only the last-layer count.
    switched48 = source.replace("if (h<=24) changed", "if (h<=48) changed")
    assert hashlib.sha256(nominal.encode()).hexdigest() == "46bbb06cd0aca3e31780aad884d49f1f48ec3406e3781f6ccf88be6fdf39b299"
    assert hashlib.sha256(switched48.encode()).hexdigest() == "6e60a72891aa4d65b0aa8d5a189aa49dd72947679d0bd551e4031e65c4cdd7c4"
    return {"nominal": nominal, "switched48": switched48}


def proof_inputs():
    old = run_path(str(REPLAY / "flat-product-phase-switched-continuation.py"))
    old["check_switched_anchor"]()
    physical = old["check_rows"]()
    with redirect_stdout(sys.stderr):
        run_path(str(REPLAY / "flat-product-phase-product-converse.py"))["check_fixtures_and_bases"]()
    # The full-history 278 converse is separate from the capped nominal planner.
    prior = REPLAY / "phase-r111-joint-captures"
    checked(REPLAY / "flat-product-phase-censored-bellman.js", "b0533affa50321dcf87f8912e7dd6cd27ad3f2ab0a2de1c45862d84ae030c07b")
    checked(prior / "nominal.jsonl", "ca5272255b9347131b2e73daa025b87622f3c33b9063fdf8c70b0c64c4bb0018")
    assert (prior / "nominal.exit").read_bytes() == b"0\n"
    converse = run_path(str(REPLAY / "flat-product-phase-full-law-audit.py"))["nominal_lower"](prior / "nominal.jsonl")
    assert converse == F(2276575517214829069, 45515100937101770752) > TARGET
    nominal = checked(CAPTURES / "nominal-plan.out", "d428230f26e494cb2c390b3964acb768130d3ab7cf7bfee0bb004e90594833c0")
    assert nominal.decode().splitlines() == ["nominal_planning_states=7347990", f"planning_grid_reliability=967255345/{Q}"]
    for name in ("nominal-plan-build", "nominal-plan", "build", "run48"):
        assert (CAPTURES / (name + ".exit")).read_bytes() == b"0\n"
    return physical, converse


def ceil_scaled(value, scale):
    scaled = value * scale
    return -(-scaled.numerator // scaled.denominator)


def certificate():
    physical, converse = proof_inputs()
    grid_risk = F(Q - 967255345, 2 * Q)
    beta = F(17 * Q, 17 * Q + 100)
    nominal_bound = beta**SHOTS * (grid_risk - F(SHOTS + 1, 2 * Q))
    # Downward rounding of the nominal lower anchor, checked independently.
    L_grid = -ceil_scaled(-nominal_bound, U)
    n = (17 * Q)**SHOTS * (Q - 967255345 - SHOTS - 1) * U
    d = (17 * Q + 100)**SHOTS * 2 * Q
    assert L_grid == n // d == 4_958_642_471_569
    L = F(L_grid, U)
    a, anchor = F(A, D), F(B, U)
    M = anchor + SHOTS * (T - a)
    assert 0 < L < anchor < TARGET and a < T and M < F(1, 2)
    V = 2 / (F(6, 125) - T)
    curvature_squared = 4 * M * (1 - M) * V**2 * comb(SHOTS, 2)
    C = 3588
    assert (C - 1)**2 <= curvature_squared < C**2
    endpoints = []
    for r in (49_232_099, 49_232_100):
        radius = F(r, D)
        assert a < radius < T
        bound = anchor + (radius - a) * ((anchor - L) / a + F(C, 2) * radius)
        # A separate integer expression for the same rational and ceiling.
        delta = r - A
        num = 2 * A * D**2 * B + 2 * delta * (B - L_grid) * D**2 + C * delta * r * A * U
        den = 2 * A * D**2 * U
        assert bound == F(num, den)
        rounded = ceil_scaled(bound, U)
        assert rounded == (U * num + den - 1) // den
        endpoints.append({"radius_grid_numerator": r, "exact_bound": str(bound), "risk_upper_grid_numerator": rounded,
                          "strict_exact_pass": bound < TARGET, "strict_grid_pass": rounded < U // 20})
    assert [row["risk_upper_grid_numerator"] for row in endpoints] == [4_999_999_999_522, 5_000_000_000_371]
    assert [row["strict_exact_pass"] for row in endpoints] == [True, False]
    assert [row["strict_grid_pass"] for row in endpoints] == [True, False]
    diagnostic = checked(CAPTURES / "run48.out", "da6cbd304ba5fee55bc5eb6e3c99b7775d4e8e4bdc1eab7800ce6c151eb0db2f")
    assert diagnostic.decode().splitlines() == [
        "caps=14,14,14,14,5,14 tune=50000 shared_penalty=50000 orbit_states=7347990 oriented_states=225622639",
        "planning_grid_reliability=966414872/1073741824",
        "orientation_complete",
        "switched_entries=17094299",
        "joint_tv radius_ppm=49.240000 raw_tv=49240000/1000000000000 risk=[5000002801028,5000002801307]/100000000000000 strict_pass=0",
    ]
    lo, hi = 5_000_002_801_028, 5_000_002_801_307
    assert hi - lo == SHOTS and F(lo, U) > TARGET
    return {"physical": physical, "full_record_278_lower": str(converse), "shots": SHOTS, "planning_grid": Q,
            "nominal_grid_risk": str(grid_risk), "beta": str(beta), "nominal_lower_grid_numerator": L_grid,
            "radius_grid": D, "risk_grid": U, "anchor_radius_grid_numerator": A, "anchor_upper_grid_numerator": B,
            "risk_ceiling": str(M), "variance_bound": str(V), "curvature_squared_bound": str(curvature_squared),
            "curvature_bound": C, "endpoints": endpoints,
            "direct_switched48": {"radius_grid_numerator": 49_240_000, "risk_lower_grid_numerator": lo,
                                  "risk_upper_grid_numerator": hi, "strict_pass": False}}


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit-source", choices=("nominal", "switched48"))
    args = parser.parse_args()
    sources = native_sources()
    if args.emit_source:
        print(sources[args.emit_source], end="")
    else:
        print(json.dumps(certificate(), indent=2))


if __name__ == "__main__":
    main()
