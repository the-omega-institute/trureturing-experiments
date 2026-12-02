#!/usr/bin/env python3
"""Arb certificate for charged four-dimensional companions of the 609-shell route."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
BASELINE = HERE / "ch39-finite-routed-wilson-trace.py"
BASELINE_SHA = "172df6849f70abccbaf823113bfd0e31db5d6df22e68b6914c7eeaf5e3f218d9"
K = 29 * 609
DELTA_B = F(K, 180)
DELTA_B11 = F(K, 900)
SINGLET = (1, 1, 1)
STEP = F(1, 128)
COMMON = F("26.65176")
TOL = F(".001")
CUT_FLOOR = F(".15")
RETUNED_CAP = F(".000586")
FAR_CAP = F(".000911")
BASELINE_CEILING = F(".000736")
LIGHT_MAX = 10**9
FAR = 1100 * 10**12
MIDDLE = (400 * 10**12, 410 * 10**12)
RETUNED = (930 * 10**12, 932 * 10**12)
NEAR = (998 * 10**12, 1002 * 10**12)
MIDDLE_CUT = F("26.40")
RETUNED_TIME = F("26.650405")
FIXED_BOUNDS = {
    MIDDLE: (F("1.25"), F("1.38")),
    RETUNED: (F(".00222"), F(".00248")),
    NEAR: (F(".00066"), F(".00090")),
}


def require(condition, explanation):
    if not condition:
        raise ArithmeticError(explanation)


def ball(value):
    exact = F(value)
    return arb(exact.numerator) / exact.denominator


def box(left, right):
    return ball(left).union(ball(right))


def load_flow():
    require(sha256(BASELINE.read_bytes()).hexdigest() == BASELINE_SHA, "609 source digest")
    trace = run_path(str(BASELINE))
    previous = trace["load"]("ch39-berend-c3-minimum-count-temperature.py")
    count = trace["load"](previous["SOURCE"])
    wall = trace["load"]("ch39-c5-wall-angle-all-scale.py")
    wall["make_flow"]()  # Recheck the flat-wall and nearby stable tower gaps.
    _, low = count["sources"]()
    source = low["load"](low["GROUP"])

    def scalar_terms(charge):
        index, casimir = source["invariants"](charge, *SINGLET[1:])
        beta = tuple(F(K, 3) * ti for ti in index)
        matrix = tuple(tuple(K * ti * (4 * cj + (F(2, 3) * adj if i == j else 0))
                             for j, cj in enumerate(casimir))
                       for i, (ti, adj) in enumerate(zip(index, source["ADJOINT"], strict=True)))
        return index, casimir, beta, matrix

    index, casimir, beta, matrix = scalar_terms(SINGLET[0])
    require(index == casimir == (F(1, 60), 0, 0), "singlet index and Casimir")
    require(beta == (DELTA_B, 0, 0) and matrix == ((DELTA_B11, 0, 0), (0, 0, 0), (0, 0, 0)),
            "nonzero entries of the charged beta")
    neutral_index, neutral_casimir, neutral_beta, neutral_matrix = scalar_terms(0)
    require(not any((*neutral_index, *neutral_casimir, *neutral_beta,
                     *(value for row in neutral_matrix for value in row))),
            "all neutral coefficients vanish identically")

    flow = count["make_flow"](low)
    require((COMMON, TOL) == (trace["COMMON"], trace["TOL"]), "reference time and tolerance")
    require(arb(23) < (arb(10**13) / flow.mu0).log() < ball(MIDDLE_CUT)
            < ball(RETUNED_TIME) < ball(COMMON) < flow.end, "time coverage")
    require(max(trace["ANGLES"]) <= wall["DOMAIN"][1], "609 angle box inside tower certification")
    require(all(row[j] >= 0 for i, row in enumerate(source["SM_MATRIX"])
                for j in range(3) if i != j), "SM off-diagonal cooperative signs")
    require(all(value >= 0 for value in source["SM_MATRIX"][0]),
            "SM hypercharge row sign")
    for q, weak, color, _, _ in flow.fields:
        ti, ci = source["invariants"](q, weak, color)
        require(all(value >= 0 for value in (*ti, *ci, *source["ADJOINT"])),
                "nonnegative matter indices and Casimirs")
    require(all(c > 0 for c in flow.c[:3]) and all(d > 0 for d in flow.d),
            "gauge/top cooperative signs")

    one = ball(DELTA_B) / (2 * arb.pi())
    two = ball(DELTA_B11) / (8 * arb.pi()**2)
    rows = []
    for i, (row, top) in enumerate(zip(flow.coeffs, flow.c, strict=True)):
        active = i in (0, 3)
        extra = (one, (two, arb(0), arb(0))) if active else (arb(0), (arb(0),) * 3)
        row = (*row, extra)
        require(sum(sum(map(abs, cols)) for _, cols in row) / 100 + abs(top) < ball(F(1, 4)),
                "1/4 row Lipschitz bound for both reduced flows when A_i > 10 and L < 0")
        rows.append(row)
    flow.coeffs = tuple(rows)
    require(flow.self_top + sum(flow.d) / 100 < ball(F(1, 4)), "1/4 top Lipschitz bound")
    return flow, trace["ANGLES"], trace["TOP"], one, two, low, source


def one_loop_and_light(flow, angles, top, one, low, group):
    tolerance = ball(TOL)
    necessary = 2 * tolerance / one
    sufficient = ball(TOL - BASELINE_CEILING) / one
    require(ball(".000128") < necessary < ball(".000129"), "sharp-threshold necessary log cap")
    require(ball(".0000169") < sufficient < ball(".000017"), "sharp-threshold sufficient log cap")
    print("one-loop sharp shift: necessary log cap", necessary.str(12),
          "sufficient log cap", sufficient.str(12), flush=True)

    # The original one-loop-only zero layer already misses the difference D23.
    u = ball(COMMON)
    original = tuple(box(*(F(m*m, flow.mu0**2) + 2 * (q * F(flow.kk, flow.mu0 * 10**9) * t)**2
                           for t in angles)) for q, _, _, _, m in flow.fields)
    d23 = flow.initial[4] - flow.coeffs[4][0][0] * u
    for squared_mass, (beta, _) in zip(original, flow.coeffs[4][1:-1], strict=True):
        exposure = ((squared_mass * (-2 * u).exp()).expint(1) - squared_mass.expint(1)) / 2
        d23 -= beta * exposure
    # Bound the two individual omitted one-loop matter rows separately.
    scalar_tail, dirac_tail = low["tower_bounds"](flow.kk)
    scalar_budget = sum(F(copies, 3) * sum(group["invariants"](q, w, c)[0][1:])
                        for q, w, c, copies, _ in flow.fields)
    dirac_budget = sum(sum(group["dirac_group"](((q, w, c),))[0][1:])
                       for q, w, c, _, _ in flow.fields[:5])
    tail = (scalar_tail * ball(scalar_budget) + dirac_tail * ball(dirac_budget)) * u / (2 * arb.pi())
    require(ball(".6285") < d23 - tail and d23 + tail < ball(".6288"),
            "actual one-loop D23 excludes a pure-hypercharge repair at the old scale")
    print("original one-loop D23 at old scale in (.6285,.6288)", flush=True)

    # On any hypothetical positive full solution, z = y_t^2 satisfies
    # z' <= c z^2 through u=20. Hypercharge matter always screens.
    cap = 1 / (1 / ball(top[1])**2 - 20 * flow.self_top)
    require(cap > 0, "finite top comparison to u=20")
    w15 = (-(arb(LIGHT_MAX) / flow.mu0)**2 * arb(-30).exp()).exp()
    upper = flow.initial[0] + 20 * flow.c[0] * cap - 5 * one * w15
    require(upper < -13 and 20 < (arb(10**13) / flow.mu0).log(), "light positivity obstruction")
    q1_mass = arb(2).sqrt() * flow.kk * box(*angles) / 10**9
    require(ball("1.95e8") < q1_mass < ball("1.96e8") < LIGHT_MAX, "unit-charge KK angle mass")
    print("light: A1(20) upper =", upper.str(12), "on any positive trajectory, a contradiction", flush=True)


def spread_bounds(differences):
    first, second = differences
    values = (first, second, first + second)
    return max(v.abs_lower() for v in values), max(v.abs_upper() for v in values)


def integrate(flow, angles, top, mass, samples):
    """Enclose the full tower as a forced zero-layer system through 10^15 GeV."""
    scaled_kk = F(flow.kk, flow.mu0 * 10**9)
    original = tuple(box(*(F(m*m, flow.mu0**2) + 2 * (q * scaled_kk * t)**2 for t in angles))
                     for q, _, _, _, m in flow.fields)
    masses = (*original, box(*(F(m, flow.mu0)**2 for m in mass)))
    state = (*flow.initial[:-1], 2 * box(*top).log())
    disturbance = arb(0, flow.eps.abs_upper())
    last = int((flow.end / ball(STEP)).floor().unique_fmpz())
    sampled = {}
    min_inverse = arb(100)
    for n in range(last + 1):
        start = n * STEP
        t = ball(start)
        h = ball(STEP) if n < last else flow.end - t
        require(0 < h <= ball(STEP), "final time tube ends at the physical upper endpoint")
        time = t.union(t + h)
        wide = tuple(x + arb(0, flow.pad) for x in state)
        require(all(a > 10 for a in wide[:3]) and wide[-1] < 0, f"physical time tube at {start}")
        speed, = flow.derivatives(time, wide, masses, 0)
        require(all(h * (abs(v) + flow.eps) < flow.pad for v in speed), f"first-exit bound at {start}")
        local = tuple(x + arb(0).union(h) * (v + disturbance)
                      for x, v in zip(state, speed, strict=True))
        require(all(a > 10 for a in local[:3]) and local[-1] < 0, f"refined tube at {start}")
        min_inverse = min(min_inverse, *(a.lower() for a in local[:3]))
        speed, _, third = flow.derivatives(time, local, masses, 2)
        require(start < 23 or all(rate + disturbance < 0 for rate in speed[3:5]),
                f"both differences decrease on physical tube at {start}")
        first, second = flow.derivatives(t, state, masses, 1)

        def advance(duration):
            error = arb(0, (flow.eps * duration * (duration / 4).exp()).abs_upper())
            return tuple(x + duration * (v + duration * (a / 2 + duration * j / 6)) + error
                         for x, v, a, j in zip(state, first, second, third, strict=True))

        for sample in samples:
            if start <= sample < start + STEP:
                duration = ball(sample - start)
                require(0 <= duration < h, "sample covered by time tube")
                sampled[sample] = advance(duration)[3:5]
        state = advance(h)
    require(set(sampled) == set(samples), "every requested sample covered")
    return sampled, min_inverse


def numeric_certificates(flow, angles, top):
    edges = [top[0] + k * (top[1] - top[0]) / 8 for k in range(9)]
    top_cells = tuple(zip(edges[:-1], edges[1:], strict=True))
    for mass, cells, other in ((MIDDLE, (top,), MIDDLE_CUT),
                               (RETUNED, top_cells, RETUNED_TIME), (NEAR, top_cells, None)):
        fixed_lo, fixed_hi = arb(100), arb(0)
        other_hi, minimum = arb(0), arb(100)
        for top_cell in cells:
            times = (COMMON,) if other is None else (COMMON, other)
            hits, a_min = integrate(flow, angles, top_cell, mass, times)
            minimum = min(minimum, a_min)
            lo, hi = spread_bounds(hits[COMMON])
            fixed_lo, fixed_hi = min(fixed_lo, lo), max(fixed_hi, hi)
            if mass == MIDDLE:
                d12, d23 = hits[other]
                require(d12 < -ball(CUT_FLOOR) and d23 > ball(CUT_FLOOR),
                        f"all-scale cut: D12={d12}, D23={d23}")
            if mass == RETUNED:
                other_hi = max(other_hi, spread_bounds(hits[other])[1])
        print(f"mass={mass} fixed spread bounds {fixed_lo.str(12)}, {fixed_hi.str(12)}, "
              f"A_i > {minimum.str(12)}, second-time ceiling {other_hi.str(12)}", flush=True)
        expected_lo, expected_hi = FIXED_BOUNDS[mass]
        require(ball(expected_lo) < fixed_lo <= fixed_hi < ball(expected_hi), f"fixed spread on {mass}")
        if mass == RETUNED:
            require(other_hi < ball(RETUNED_CAP), "second common time passes on the retuned mass box")


def decoupling(flow, one, two):
    # The charged and original flows lie in the physical tube for all larger
    # masses by comparison with the numerical near band and the original.
    z = (arb(FAR) / (flow.mu0 * ball(COMMON).exp()))**2
    # e^(2v) >= 1+2v for the backward time lag v. Both flows use the same
    # omitted-tower bound; differences are projected directly.
    require(2 * z > ball(F(1, 4)), "integrable endpoint exponential bound")
    tail = (one + two / 10) * (-z).exp() / (2 * z - ball(F(1, 4)))
    tower_error = 8 * flow.eps * ((ball(COMMON) / 4).exp() - 1)
    cap = ball(BASELINE_CEILING) + tail + tower_error
    require(cap < ball(FAR_CAP) < ball(TOL), "uniform strict high-mass pass")
    print("heavy: smooth change <", (tail + tower_error).str(12),
          "combined spread <", cap.str(12), flush=True)


def make_figure(destination):
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.ticker import NullFormatter

    blue, green = "#215a83", "#18775f"
    with plt.rc_context({"font.family": "DejaVu Sans", "svg.fonttype": "path",
                         "svg.hashsalt": "ch39-routed-shell-charged-threshold"}):
        fig, ax = plt.subplots(figsize=(9, 4.5))
        fig.subplots_adjust(left=.27, right=.95, top=.83, bottom=.26)
        ax.set(xscale="log", xlim=(2.5e-4, 1.8), ylim=(-.6, 3.6),
               xlabel=r"Certified inverse-coupling spread $\Delta$")
        ax.set_yticks([3, 2, 1, 0], ["4.00–4.10 × 10¹⁴", "9.30–9.32 × 10¹⁴",
                                           "9.98–10.02 × 10¹⁴", "≥ 1.10 × 10¹⁵"])
        ax.axvspan(2.5e-4, float(TOL), color="#edfaf3")
        ax.axvline(float(TOL), color="#ab4a31", linestyle="--", linewidth=1.2)
        ax.text(float(TOL)*1.08, 3.37, "tolerance 0.001", color="#923b27", fontsize=9)
        ax.set_xticks([.0003, .001, .01, .1, 1], ["0.0003", "0.001", "0.01", "0.1", "1"])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.grid(axis="x", which="major", color="#dce4e8", linewidth=.8)
        ax.set_axisbelow(True)
        for spine in ("top", "left", "right"):
            ax.spines[spine].set_visible(False)
        ax.tick_params(axis="y", length=0, pad=11)

        for y, band in zip((3, 2, 1), (MIDDLE, RETUNED, NEAR), strict=True):
            lower, upper = (float(bound) for bound in FIXED_BOUNDS[band])
            ax.hlines(y, lower, upper, color=blue, linewidth=3)
            ax.plot((lower, upper), (y, y), "|", markersize=10, color=blue)
        for y, cap, color in ((0, FAR_CAP, blue), (1.77, RETUNED_CAP, green)):
            bound = float(cap)
            ax.annotate("", xy=(bound/1.55, y), xytext=(bound, y),
                        arrowprops={"arrowstyle": "-|>", "color": color, "lw": 2})
            ax.plot(bound, y, "|", markersize=9, color=color)
        ax.text(.0028, 1.77, "new common scale", va="center", color=green, fontsize=9)
        ax.text(.0028, 0, "upper bound", va="center", color=blue, fontsize=9)

        fig.text(.06, .93, "Gauge thresholds of 17,661 charged companions",
                 fontsize=17, fontweight="bold", color="#162f3d")
        fig.text(.06, .865, "Common scalar mass (GeV)", fontsize=10, color="#536572")
        fig.text(.27, .065, "Blue marks use the original common scale. The 4.00–4.10 × 10¹⁴ GeV band\n"
                          "also has Δ > 0.15 at every scale in the physical window.",
                 fontsize=8.5, color="#536572")
        metadata = {"Date": None} if destination.suffix == ".svg" else None
        fig.savefig(destination, metadata=metadata)
        if destination.suffix == ".svg":
            lines = destination.read_text(encoding="utf-8").splitlines()
            destination.write_text("\n".join(line.rstrip() for line in lines) + "\n", encoding="utf-8")
        plt.close(fig)


def main():
    ctx.prec, ctx.threads = 160, 1
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--figure", type=Path, help="save a plot of the certified bounds (needs matplotlib)")
    args = parser.parse_args()
    flow, angles, top, one, two, low, group = load_flow()
    one_loop_and_light(flow, angles, top, one, low, group)
    numeric_certificates(flow, angles, top)
    decoupling(flow, one, two)
    if args.figure is not None:
        make_figure(args.figure)


if __name__ == "__main__":
    main()
