#!/usr/bin/env python3
"""Verify both serialized Cycle 11 runs and write the report and manifest."""

import hashlib
import json
from math import floor, log10
from pathlib import Path

from verify_cycle11 import (BENCHMARKS, CUTOFFS, DIAGONALS, SIZES, arb, ctx,
                            ellipse_error, rank, stable_ceil, thresholds)

ROOT = Path(__file__).resolve().parent
METHODS = ("CG", "Cheb", "Lap_Cheb", "Lap_PCG", "Mplus_PCG")
ARCHIVE = ("verify_cycle11.py", "crosscheck_cycle11.py", "out_256.json",
           "out_320.json", "run_256.log", "run_320.log", "crosscheck.log",
           "summary_tables.md")


def decode(value):
    if isinstance(value, str):
        tag, midpoint, radius = value.split(":")
        assert tag == "dyadic"
        ball = arb(tuple(map(int, midpoint.split(","))), tuple(map(int, radius.split(","))))
        assert ball.is_finite()
        return ball
    if isinstance(value, dict):
        return {key: decode(child) for key, child in value.items()}
    if isinstance(value, list):
        return [decode(child) for child in value]
    assert type(value) is int
    return value


def compare(left, right, path, counts):
    assert type(left) is type(right), path
    if isinstance(left, dict):
        assert left.keys() == right.keys(), path
        for key in left:
            compare(left[key], right[key], f"{path}.{key}", counts)
    elif isinstance(left, list):
        assert len(left) == len(right), path
        for index, (x, y) in enumerate(zip(left, right)):
            compare(x, y, f"{path}[{index}]", counts)
    elif isinstance(left, arb):
        assert left.overlaps(right), (path, left, right)
        counts["balls"] += 1
    else:
        assert left == right, (path, left, right)
        counts["integers"] += 1


def verify_spectrum(data, n):
    values = data["values"]
    assert len(values) == n and data["min"] > 0
    assert all(values[j].mid() <= values[j + 1].mid() for j in range(n - 1))
    assert data["min"].overlaps(values[0]) and data["max"].overlaps(values[-1])
    assert data["condition"].overlaps(data["max"] / data["min"])


def verify_solvers(solvers, plain, lap):
    for method in METHODS:
        result = solvers[method]
        assert 1 <= result["iterations"] <= 100000
        assert result["residual"] > 0 and result["residual"] < arb("1e-10")
        assert result["excess"] > 0
    for key, spectrum in (("lap_endpoints", lap), ("measured_endpoints", plain)):
        lower, upper = solvers[key]
        assert 0 < lower < spectrum["min"] and upper > spectrum["max"]


def verify_theorems(result, prec):
    assert tuple(map(int, result["sizes"])) == SIZES
    assert tuple(map(int, result["diagonal"])) == DIAGONALS
    assert tuple(map(int, result["blocks"])) == (32, 64, 128, 256)
    assert tuple(map(int, result["surrogates"])) == tuple(t for _, t in BENCHMARKS)
    box = result["box"]
    assert box["c_box_lb"] == arb(3) / 16
    for key in ("full", "half"):
        portion = box[key]
        assert portion["leaves"] == portion["evaluations"] == (32768 if key == "full" else 16384)
        assert portion["tree_nodes"] == 2 * portion["leaves"] - 1
        assert portion["lower_bound"] == box["c_box_lb"]
    assert abs(result["gamma1"] - arb("14.13472514173469379045725198")) < arb("1e-26")
    for size, data in result["sizes"].items():
        n = int(size)
        lap, spatial = data["laplace"], data["spatial"]
        for name in ("G", "A", "Laplace"):
            verify_spectrum(lap[name], n)
        for name in ("M", "Mplus", "Ktilde_M"):
            verify_spectrum(spatial[name], n)
        assert lap["K_inverse_norm_bound"] < 4*n
        assert lap["diff_mass"].contains(1) and lap["diff_energy"].overlaps(lap["L"])
        assert lap["Euler"] < lap["Laplace"]["min"] and lap["L"] < lap["Laplace"]["max"]
        for name in ("K_inverse_error", "Ktilde_inverse_error", "K_cholesky_error"):
            assert lap[name].upper() < arb(2)**(-prec + 50) and lap[name].contains(0)
        for name in ("factor_error", "rank_one_error", "factor_inverse_error",
                     "inverse_M_error", "inverse_Mplus_error", "apply_M_error",
                     "apply_Mplus_error"):
            assert spatial[name].contains(0)
        if n <= 16:
            assert spatial["direct_integration_error"].contains(0)
            assert spatial["extension_error"].contains(0)
        assert spatial["M"]["min"] > spatial["Mplus"]["min"] > 1
        assert spatial["M_test"].overlaps(n * lap["L"] / (n - 1))
        assert spatial["Mplus_test"].overlaps((n + 1) * lap["L"] / n)
        assert spatial["M_test"] < spatial["M"]["max"]
        assert spatial["Mplus_test"] < spatial["Mplus"]["max"]
        mertens = spatial["mertens"]
        assert mertens["identity_checks"] == (3*n if n <= 64 else 0)
        assert mertens["mass"].overlaps(arb(n-1) / n)
        assert mertens["mass_direct"].overlaps(mertens["mass"])
        assert mertens["quotient_direct"].overlaps(mertens["quotient"])
        assert mertens["quotient"].overlaps(mertens["lower"] + mertens["correction"])
        assert mertens["quotient"] > mertens["lower"] or (
            mertens["correction"].contains(0) and mertens["quotient"].overlaps(mertens["lower"]))
        assert mertens["quotient"] < spatial["Ktilde_M"]["max"]
        assert data["d_N_squared"] > 0
        verify_solvers(data["exact_solvers"], lap["G"], lap["Laplace"])
        if n >= 32:
            zero = lap["zero_vectors"]
            assert zero["full"]["start"] == 1 and (zero["sqrt"]["start"]-1)**2 < n <= zero["sqrt"]["start"]**2
            assert (zero["source_3_4"]["start"] - 1)**4 < n**3 <= zero["source_3_4"]["start"]**4
            assert all(lap["Laplace"]["min"] < entry["quotient"] < lap["Laplace"]["max"]
                       for entry in zero.values())
            x = data["obstruction"]
            assert x["m"] == n//16 and x["trace"] > 0 and x["norm"] > 0
            assert len(x["raw_values"]) == n//4
            for name, record in x["ranks"].items():
                raw = name.startswith("G")
                expected = arb(n).log() / (4*n*n if raw else 8*n) if name.endswith("log") else (
                    arb(1) / (5*n*n if raw else 10*n))
                tau = record["tau"]
                assert tau.overlaps(expected)
                cap = (arb(n*n) / 2 if raw else arb(n)) * tau
                formula = (x["trace"] - (x["m"]-1) * cap) / x["norm"]
                assert record["continuous_lower"].overlaps(formula)
                assert stable_ceil(formula) == record["ceil"] <= record["rank"]
                values = x["raw_values"] if raw else x["scaled_values"]
                assert len(values) == n // 4
                assert rank(values, tau) == record["rank"]
                if not raw and n <= 256:
                    assert all(y.overlaps(z) for y, z in zip(values, result["blocks"][size]["full"]["separated"]))
    for n, t in BENCHMARKS:
        surrogate = result["surrogates"][str(t)]
        assert surrogate["n"] == n and surrogate["scaled_error"] > 0
        for kind in ("plain", "laplace", "spatial"):
            verify_spectrum(surrogate[kind], n)
        verify_solvers(surrogate["solvers"], surrogate["plain"], surrogate["laplace"])
    for size, block in result["blocks"].items():
        n = int(size)
        assert tuple(map(int, block["cutoffs"])) == CUTOFFS
        for t in CUTOFFS:
            for section, data in block["cutoffs"][str(t)].items():
                size_expected = n // (4 if section == "separated" else 2)
                for values in (block["full"][section], data["truncated"], data["tail"]):
                    assert len(values) == size_expected
                for k, tau in enumerate(thresholds()):
                    full = rank(block["full"][section], tau)
                    trunc = rank(data["truncated"], tau)
                    trunc_half = rank(data["truncated"], tau / 2)
                    tail = rank(data["tail"], tau)
                    tail_half = rank(data["tail"], tau / 2)
                    assert (full, trunc, trunc_half, tail, tail_half) == tuple(
                        data[key][k] for key in ("full_rank", "truncated_rank", "truncated_half_rank",
                                                 "tail_rank", "tail_half_rank"))
                    assert data["weyl_lower"][k] == max(0, full - trunc_half) <= tail_half
    for k, diag in result["diagonal"].items():
        assert diag["matrix"].overlaps(diag["integral"])
        assert diag["offset"].overlaps(diag["integral"] - arb(int(k)).log() / 2)
        assert diag["offset"] > -8
        assert abs(diag["k_times_correction"] - 1) < arb(3) / 50
    quad = result["quadrature"]
    assert quad["check_order"] == quad["order"] + 6 and quad["panels"] == 800
    assert quad["entry_error_bound"] < arb("1e-40") and quad["check_error_bound"] < arb("1e-40")
    quad_order = quad["order"]
    assert quad["entry_error_bound"].overlaps(ellipse_error(256, 400, quad_order))
    assert quad["check_error_bound"].overlaps(ellipse_error(64, 400, quad_order + 6))
    assert quad["difference"] < ellipse_error(64, 400, quad_order) + quad["check_error_bound"]


def number(x, digits=8):
    return format(float(x.mid()), f".{digits}g")


def upper(x, digits=4):
    """Print a decimal upper bound rounded outward with Arb."""
    exponent = floor(log10(float(x.upper())))
    step = arb(10)**(exponent + 1 - digits)
    c = (x.upper() / step).upper().ceil().unique_fmpz()
    assert c is not None
    return f"{int(c)}e{exponent + 1 - digits}"


def rank_string(values):
    return "/".join(map(str, values))


def build_summary(data, counts):
    lines = ["# Cycle 11 dual-precision FLINT/Arb verification", "",
             f"At 256 and 320 bits, all {counts['balls']:,} recorded Arb balls intersect "
             f"and all {counts['integers']:,} integers agree. Both runs used python-flint 0.9.0. "
             "Table values are rounded interval midpoints except where an upper or lower bound is marked. "
             "The JSON files retain every ordered eigenvalue and singular value enclosure. "
             "Arb certifies the exact polar orthonormalization of the float64 proposals and bounds "
             "the ensuing symmetric or two-sided residual by matrix norms.", ""]

    def heading(name, paragraph=None):
        lines.extend([f"## {name}", ""])
        if paragraph:
            lines.extend([paragraph, ""])

    def table(headers, rows):
        lines.append("| " + " | ".join(headers) + " |")
        lines.append("| " + " | ".join("---" for _ in headers) + " |")
        for row in rows:
            lines.append("| " + " | ".join(map(str, row)) + " |")
        lines.append("")

    def trio(spec):
        return " / ".join(number(spec[key]) for key in ("min", "max", "condition"))

    sizes = data["sizes"]
    box = data["box"]
    heading("1. Exact Gram and Laplace preconditioner",
            f"The common certified lower bound is c_box_lb = {number(box['c_box_lb'])}. "
            "Both the half-box (using zeta conjugation symmetry) and the full box were verified on dyadic covers. "
            f"FLINT isolated γ₁ in {data['gamma1'].str(31, more=True)}.")
    table(("Box", "Certified leaves", "Zeta evaluations", "Rounded-down lower bound"),
          ((key, box[key]["leaves"], box[key]["evaluations"],
            box[key]["lower_bound"].str(25, radius=False)) for key in ("full", "half")))
    table(("N", "G min / max / κ₂", "A min / max / κ₂", "(A, K) min / max / κ₂",
           "Euler lower bound", "L_N"),
          ((n, trio(v["laplace"]["G"]), trio(v["laplace"]["A"]), trio(v["laplace"]["Laplace"]),
            number(v["laplace"]["Euler"]), number(v["laplace"]["L"])) for n, v in sizes.items()))
    table(("N", "K inverse Frobenius error upper", "Ktilde inverse Frobenius error upper",
           "K inverse norm upper", "Full-span quotient", "√N-span quotient", "Source N^(3/4)-span quotient"),
          ((n, upper(v["laplace"]["K_inverse_error"]), upper(v["laplace"]["Ktilde_inverse_error"]),
            upper(v["laplace"]["K_inverse_norm_bound"]), *(
                number(v["laplace"]["zero_vectors"][key]["quotient"]) if "zero_vectors" in v["laplace"] else "—"
                for key in ("full", "sqrt", "source_3_4"))) for n, v in sizes.items()))

    heading("2. Surrogate spectra and deterministic solvers",
            "The Cycle 6 surrogate uses H = 1/8 and p = 8. Iteration / squared true excess is shown "
            "for each method. Both the recomputed float64 stopping residual and the Arb residual "
            "satisfy 10⁻¹⁰ (absolute for scaled surrogates, relative for exact G). "
            "The scaled spectral differences and minimum eigenvalues reproduce the Cycle 6 printed "
            "precision where available. At N = 128, T = 1600, the relative original-coordinate "
            f"spectral error is {number(data['surrogates']['1600']['unscaled_relative_error'], 10)}.")
    table(("N", "T", "Â min / max / κ₂", "(Â, K) min / max / κ₂",
           "(unscaled Â, M+) min / max / κ₂", "‖A−Â‖₂"),
          ((s["n"], t, trio(s["plain"]), trio(s["laplace"]), trio(s["spatial"]),
            number(s["scaled_error"])) for t, s in data["surrogates"].items()))

    def solver_row(solvers):
        return [f"{solvers[m]['iterations']} / {number(solvers[m]['excess'], 5)}" for m in METHODS]

    table(("System", "CG", "Chebyshev", "K-Chebyshev", "K-PCG", "M+-PCG", "Largest residual upper"),
          [(f"G{n}", *solver_row(s), upper(max((s[m]["residual"] for m in METHODS), key=lambda x: x.upper())))
           for n, v in sizes.items() for s in [v["exact_solvers"]]] +
          [(f"Â{s['n']}, T={t}", *solver_row(r),
            upper(max((r[m]["residual"] for m in METHODS), key=lambda x: x.upper())))
           for t, s in data["surrogates"].items() for r in [s["solvers"]]])

    heading("3. Spatial truncation and Mertens–Möbius",
            "M+ keeps the completed-square row of [N,N+1]. The full interval adds a positive "
            "slope-variance rank-one term. The dense inverse discrepancies below are Frobenius upper bounds. "
            "The Mertens identity was checked in exact rational arithmetic.")
    table(("N", "(G, M) min / max / κ₂", "(G, M+) min / max / κ₂",
           "(Ktilde, M) min / max / κ₂", "Mertens lower / quotient",
           "M / M+ inverse error upper"),
          ((n, trio(s["M"]), trio(s["Mplus"]), trio(s["Ktilde_M"]),
            f"{number(s['mertens']['lower'])} / {number(s['mertens']['quotient'])}",
            f"{upper(s['inverse_M_error'])} / {upper(s['inverse_Mplus_error'])}")
           for n, v in sizes.items() for s in [v["spatial"]]))
    lines.extend([f"The exact Möbius mass is (N−1)/N at all seven sizes. "
                  f"There are {sum(v['spatial']['mertens']['identity_checks'] for v in sizes.values())} "
                  "exact deterministic Mertens–Möbius identity checks. The independent piecewise "
                  "integrals at N = 8 and 16 agree with M.", "",
                  r"For $g_m=m\alpha-\sum_{a\le m}c_a\lfloor m/a\rfloor$, the identity "
                  r"$\sum_{k\le m}\mu(k)\lfloor m/k\rfloor=1$ and Möbius inversion give "
                  r"$C_m=\alpha-\sum_{k\le m}\mu(k)g_{\lfloor m/k\rfloor}$. "
                  r"For the Möbius vector, $\alpha=0$ and every jump below $N$ vanishes except at 1. "
                  r"The mass telescopes to $(N-1)/N$. The $m<N$ terms of the $\widetilde K$ energy "
                  r"give the Mertens sum, and the final term adds the nonnegative $C_N^2/N$.", ""])

    quad = data["quadrature"]
    heading("4. Common-threshold tails and compression obstruction",
            f"The certified entrywise quadrature error is at most {upper(quad['entry_error_bound'])} "
            f"uniformly on the grid (H = 1/2, p = {quad['order']}). "
            f"At N = 64, T = 400 the p + 6 comparison differs entrywise by at most "
            f"{upper(quad['difference'])}. The Bernstein ellipse has ρ = 4 and imaginary height 15/32. "
            "Each singular value ball avoids the relevant thresholds. "
            "Ranks are ordered by τ = 10⁻², 10⁻³, 10⁻⁴, 10⁻⁵. "
            "The last column compares the Weyl bound with the actual tail ranks at τ/2.")
    table(("N", "T", "Block", "Full", "Cutoff", "Tail", "‖Tail‖₂", "Weyl / actual at τ/2"),
          ((n, t, key, rank_string(b["full_rank"]), rank_string(b["truncated_rank"]),
            rank_string(b["tail_rank"]), number(b["tail"][-1]),
            f"{rank_string(b['weyl_lower'])} → {rank_string(b['tail_half_rank'])}")
           for n, v in data["blocks"].items() for t, blocks in v["cutoffs"].items()
           for key, b in blocks.items()))
    lines.extend(["The next table gives ceiling lower bound / actual rank. For A the thresholds are "
                  "ln(N)/(8N) and 1/(10N). For G they are ln(N)/(4N²) and 1/(5N²). "
                  "When the ceiling is below zero the bound is vacuous.", ""])
    table(("N", "m", "tr X", "‖X‖₂", "A log", "A linear", "G log", "G linear"),
          ((n, x["m"], number(x["trace"]), number(x["norm"]),
            *(f"{r['ceil']} / {r['rank']}" for r in x["ranks"].values()))
           for n, entry in sizes.items() if "obstruction" in entry for x in [entry["obstruction"]]))
    table(("k", "d_k", "d_k − ln(k)/2", "k[d_k − ln(k)/2 − (1+γ−ln(8π))/2]"),
          ((k, number(d["integral"], 13), number(d["offset"], 11), number(d["k_times_correction"], 10))
           for k, d in data["diagonal"].items()))

    heading("Uniform cusp bound")
    lines.extend([
        r"Let $k\ge4$, $j=k-1$, $L=\lfloor j/4\rfloor$, and $R=(L+1)k$. Write "
        r"$r(y)=\lfloor y/j\rfloor-\lfloor y/k\rfloor=\sum_{\ell\ge1}\mathbf1_{[\ell j,\ell k)}(y)$ "
        r"and $h(y)=j r(y)-\lfloor y/k\rfloor$. On $[mj,mk)$ for $1\le m\le L$, "
        r"$h(y)=k-m$ and $h(4y)=k-4m$. These intervals contribute "
        r"$\sum_{m=1}^L (k-m)(k-4m)/(2mjk)\ge \tfrac12\ln(k/4)-5/8$ to $d_k$. "
        r"Here $H_L\ge\ln(L+1)\ge\ln(k/4)$.",
        "",
        r"On the rest of $(0,R)$, expansion gives $h(y)h(4y)\ge-y\,r(4y)-4y\,r(y)$. "
        r"For $c=1,4$, at most $cR/j$ intervals in $r(cy)$ meet $(0,R)$, "
        r"and each has integral $\ln(k/j)$ against $dy/y$ before clipping. "
        r"The total negative contribution on $(0,R)$ is bounded in magnitude by "
        r"$4R\ln(k/j)/j\le k(k+3)/j^2\le28/9$. "
        r"Since $|h|\le k$, the remaining tail is bounded by $k^2/(2R)\le 8/3$. "
        r"Thus $d_k\ge\tfrac12\ln k-8$ for every integer $k\ge4$.",
        "",
        r"The multiplication-by-four block gives $D_{\rm int}G_{I_0,J_0}(4D_{\rm int})^\top=2X$. "
        r"The scaled differences have product of operator norms at most $N$ and the unscaled "
        r"differences have product at most $N^2$. The trace inequality "
        r"$\operatorname{tr}X\le\sum_i\sigma_i(X)$ then yields the displayed ceiling bounds.",
        "",
    ])
    return "\n".join(lines)


def main():
    ctx.prec = 416
    runs = []
    for precision in (256, 320):
        path = ROOT / f"out_{precision}.json"
        obj = json.loads(path.read_text())
        assert obj["precision"] == precision
        result = decode(obj["results"])
        verify_theorems(result, precision)
        runs.append(result)
    counts = {"balls": 0, "integers": 0}
    compare(*runs, "results", counts)
    report = build_summary(runs[-1], counts)
    log = ("Cycle 11 crosscheck with python-flint 0.9.0\n"
           "256-bit serialized theorem inequalities: PASS\n"
           "320-bit serialized theorem inequalities: PASS\n"
           f"Arb ball intersection: {counts['balls']}/{counts['balls']} (100%)\n"
           f"Integer identity: {counts['integers']}/{counts['integers']} (100%)\n"
           "All four pillars and all recorded threshold decisions: PASS\n")
    (ROOT / "crosscheck.log").write_text(log)
    (ROOT / "summary_tables.md").write_text(report)
    (ROOT / "SHA256SUMS").write_text("".join(
        f"{hashlib.sha256((ROOT / filename).read_bytes()).hexdigest()}  {filename}\n"
        for filename in ARCHIVE))
    print(log, end="")


if __name__ == "__main__":
    main()
