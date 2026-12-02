"""Replay the pole and all-temperature graph Gibbs bounds on the 19-site shell."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq, fmpz_mat, fmpz_poly


HERE = Path(__file__).resolve().parent
CKM_INPUT = "ch39-nineteen-shell-source-coherence.json"
CKM_SHA256 = "f553e33ba942eda02322fb241f2f3ebfdbf82c6b57123099a97631e2774ef5c8"
ANCHORS = ((9246927185, 29, 443), (17407131733, 31, 389))
PRECISION = 192


def ball(value):
    value = Fraction(value)
    return arb(fmpq(value.numerator, value.denominator))


def interval(lo, hi):
    return ball(lo).union(ball(hi))


def rational_outer(value, scale=10**15):
    lo = value.lower().fmpq() * scale
    hi = value.upper().fmpq() * scale
    return [int(lo.floor()), int(hi.ceil())]


def graph():
    generators = run_path(str(HERE / "ch39-nineteen-lattice-shells.py"))
    sites = generators["shell"](867)
    sqdist = generators["square_distance"]
    fixed = [i for i, point in enumerate(sites) if len(set(point)) < 3]
    pole = sites.index((17, 17, 17))
    neighbors = [
        [int(i != j and sqdist(p, q) <= 804) for j, q in enumerate(sites)]
        for i, p in enumerate(sites)
    ]
    size = len(sites)
    degrees = list(map(sum, neighbors))
    assert (size, sum(degrees) // 2, len(fixed), degrees[pole]) == (19, 135, 7, 18)
    identity = fmpz_mat([[int(i == j) for j in range(size)] for i in range(size)])
    laplacian = fmpz_mat([
        [degrees[i] if i == j else -neighbors[i][j] for j in range(size)]
        for i in range(size)
    ])
    ones = fmpz_mat([[1] for _ in sites])
    initial = fmpz_mat([[int(i == pole)] for i in range(size)])
    assert laplacian * ones == fmpz_mat(size, 1)
    assert laplacian * initial == 19 * initial - ones
    filtered = 18 * initial - laplacian * initial
    assert filtered == ones - initial
    weights = [int(filtered[i, 0])**2 for i in range(size)]
    floor = Fraction(sum(weights[i] for i in fixed), sum(weights))
    assert floor == Fraction(1, 3)
    return sites, fixed, laplacian, identity, floor


def root_interval(poly, low, high):
    low, high = Fraction(low), Fraction(high)
    # Distinct disjoint sign brackets exhaust the factor's degree.
    low_value = poly(fmpq(low.numerator, low.denominator))
    high_value = poly(fmpq(high.numerator, high.denominator))
    assert low_value * high_value < 0
    low_sign = low_value > 0
    for _ in range(144):
        mid = (low + high) / 2
        sign = poly(fmpq(mid.numerator, mid.denominator))
        if sign == 0:
            return ball(mid)
        if (sign > 0) == low_sign:
            low = mid
        else:
            high = mid
    return interval(low, high)


def spectrum(laplacian, identity, fixed):
    x = fmpz_poly([0, 1])
    quadratic = x**2 - 28*x + 191
    cubic = x**3 - 41*x**2 + 537*x - 2201
    linear = x * (x - 11) * (x - 17) * (x - 19)
    assert laplacian.charpoly() == (
        x * quadratic * cubic**2 * (x - 11)**3 * (x - 17)**3 * (x - 19)**4
    )
    denominator = linear * quadratic * cubic
    degree = denominator.degree()
    power = identity
    moments = []
    for _ in range(degree):
        moments.append(sum(power[i, i] for i in fixed))
        power = power * laplacian
    numerator = (fmpz_poly(moments[::-1]) * denominator) // x**degree
    # Multiply the claimed partial fractions by 95 times the exact denominator.
    assert 95 * numerator == (
        35 * (denominator // x)
        + 364 * (denominator // (x - 19))
        + 76 * (x - 14) * (denominator // quadratic)
        + 190 * (x**2 - 26*x + 149) * (denominator // cubic)
    )

    cubic_roots = [root_interval(cubic, lo, hi) for lo, hi in [(8, 9), (15, 16), (17, 18)]]
    quadratic_roots = [root_interval(quadratic, lo, hi) for lo, hi in [(11, 12), (16, 17)]]
    rows = [(arb(0), 1, ball("7/19")), (arb(11), 3, arb(0)), (arb(17), 3, arb(0)),
            (arb(19), 4, ball("364/95"))]
    rows.extend((root, 1, ball("2/5")) for root in quadratic_roots)
    for root in cubic_roots:
        trace = 2 * (root**2 - 26*root + 149) / (3*root**2 - 82*root + 537)
        rows.append((root, 2, trace))
    rows.sort(key=lambda row: row[0].mid().fmpq())
    assert all(left[0] < right[0] for left, right in zip(rows, rows[1:]))
    assert sum(multiplicity for _, multiplicity, _ in rows) == 19
    assert sum(trace for _, _, trace in rows).contains(7)
    assert all(trace >= 0 and trace <= multiplicity for _, multiplicity, trace in rows)
    return rows, moments, numerator, denominator


def gibbs_mass(rows, beta):
    weights = [(-eigenvalue * beta).exp() for eigenvalue, _, _ in rows]
    return (
        sum(trace * weight for (_, _, trace), weight in zip(rows, weights))
        / sum(multiplicity * weight for (_, multiplicity, _), weight in zip(rows, weights))
    )


def derivative_terms(rows):
    terms = []
    for i, (ei, mi, ti) in enumerate(rows):
        for ej, mj, tj in rows[i+1:]:
            coefficient = (ej - ei) * (ti*mj - tj*mi)
            if coefficient != 0:
                terms.append((ei + ej, coefficient))
    return terms


def evaluate(terms, beta):
    return sum(coefficient * (-rate * beta).exp() for rate, coefficient in terms)


def prove_positive(terms, low, high, sign):
    cells = [(low, high, 0)]
    accepted = 0
    maximum_depth = 0
    while cells:
        lo, hi, depth = cells.pop()
        if sign * evaluate(terms, interval(lo, hi)) > 0:
            accepted += 1
            maximum_depth = max(maximum_depth, depth)
        else:
            if depth >= 24:
                raise ArithmeticError(f"Unresolved derivative interval [{lo}, {hi}]")
            mid = (lo + hi) / 2
            cells.extend([(lo, mid, depth + 1), (mid, hi, depth + 1)])
    return {"closed_window": [str(low), str(high)], "leaves": accepted,
            "maximum_bisection_depth": maximum_depth}


def certify_gibbs(rows):
    terms = derivative_terms(rows)
    derivative = [(rate, -rate * coefficient) for rate, coefficient in terms]
    left, right, tail_start = map(Fraction, ("0.18", "0.19", "0.6"))
    cover = {
        "derivative_numerator_negative": prove_positive(terms, Fraction(0), left, -1),
        "derivative_numerator_increasing": prove_positive(derivative, left, right, 1),
        "derivative_numerator_positive": prove_positive(terms, right, tail_start, 1),
    }
    lo, hi = map(Fraction, ("0.183189623416", "0.183189623417"))
    assert left < lo < hi < right
    assert evaluate(terms, ball(lo)) < 0
    assert evaluate(terms, ball(hi)) > 0
    minimum = gibbs_mass(rows, interval(lo, hi))
    # For beta >= 3/5, the 18 excited states each have weight < 1/120.
    assert rows[0][0] == 0 and rows[0][1] == 1 and rows[1][0] > 8
    assert ball(8 * tail_start).exp() > 120
    tail_floor = Fraction(7, 19) / (1 + Fraction(18, 120))
    tight_low, tight_high = map(Fraction, ("0.27867253630", "0.27867253633"))
    assert ball(tight_low) < minimum < ball(tight_high) < ball(tail_floor)
    return {
        "derivative_cover": cover,
        "minimizer_bracket": [str(lo), str(hi)],
        "minimum_strict_bracket": [str(tight_low), str(tight_high)],
        "tail_strict_floor": str(tail_floor),
    }


def certify_ckm(pole_floor, gibbs):
    source = (HERE / CKM_INPUT).read_bytes()
    if sha256(source).hexdigest() != CKM_SHA256:
        raise ValueError("CKM certificate differs from the pinned 36736632 input")
    data = json.loads(source)
    scale = data["bounds_denominator"]
    output = []
    for ordinal, p, q in ANCHORS:
        row, = [row for row in data["results"]
                if (row["ordinal"], row["p"], row["q"]) == (ordinal, p, q)]
        bounds = row["all_compatible"]
        x_hi = Fraction(bounds["Re_C"][1], scale)
        y_hi = Fraction(bounds["Im_C"][1], scale)
        modulus_lo = Fraction(bounds["abs_C"][0], scale)
        assert x_hi < 0 and y_hi < 0 and 0 < modulus_lo < 1
        cap = (1 - modulus_lo**2) / (2 * (1 - x_hi))
        assert cap < Fraction(1, 5) < Fraction(gibbs["minimum_strict_bracket"][0]) < pole_floor
        row_out = {
            "ordinal": ordinal, "prime_pair": [p, q],
            "full_compatible_bounds": {key: bounds[key] for key in ("Re_C", "Im_C", "abs_C")},
            "bounds_denominator": scale,
            "fixed_mass_upper_bound": str(cap),
            "fixed_mass_upper_bound_rounded_up": rational_outer(ball(cap), 10**6)[1],
            "fixed_mass_upper_bound_rounded_denominator": 10**6,
        }
        for name, alpha in (("pole_floor", pole_floor), ("gibbs_floor", Fraction("0.27867253630"))):
            excess = (ball((x_hi - alpha)**2 + y_hi**2)).sqrt() - ball(1 - alpha)
            assert excess > 0
            row_out[name + "_disk_excess_outer_units_1e15"] = rational_outer(excess)
        output.append(row_out)
    return output


def plot(rows, ckm, gibbs, path):
    import math

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    numeric = [(float(eigenvalue.mid().fmpq()), multiplicity, float(trace.mid().fmpq()))
               for eigenvalue, multiplicity, trace in rows]
    betas = [i / 1000 for i in range(601)]
    masses = []
    for beta in betas:
        weights = [math.exp(-eigenvalue * beta) for eigenvalue, _, _ in numeric]
        masses.append(sum(weight * row[2] for weight, row in zip(weights, numeric))
                      / sum(weight * row[1] for weight, row in zip(weights, numeric)))
    matplotlib.rcParams.update({"svg.hashsalt": "ch39-shell-laplacian-preparation", "font.size": 10})
    fig, ax = plt.subplots(figsize=(7.7, 4.6), layout="constrained")
    ax.plot(betas, masses, color="#00677c", linewidth=2, label="Graph Gibbs mass")
    ax.axhline(1/3, color="#725390", linestyle="--", label="Sharp pole-preparation floor (1/3)")
    for row, color in zip(ckm, ("#b05024", "#755b42")):
        bound = row["fixed_mass_upper_bound_rounded_up"] / 10**6
        ax.axhline(bound, color=color, linestyle=":",
                   label=f"CKM cap, zero {row['ordinal']:,} ({bound:.6f})")
    beta_min = float(Fraction(gibbs["minimizer_bracket"][0]))
    mass_min = float(Fraction(gibbs["minimum_strict_bracket"][0]))
    ax.scatter([beta_min], [mass_min], color="#00677c", zorder=3)
    ax.annotate("Certified minimum\n≈ 0.278673", (beta_min, mass_min), (-18, -20),
                textcoords="offset points", ha="right", va="top",
                arrowprops={"arrowstyle": "-", "color": "#50656b"})
    ax.set(xlabel="Inverse temperature β", ylabel="Probability on the seven fixed sites",
           xlim=(0, .6), ylim=(.12, .39))
    ax.grid(axis="y", alpha=.2)
    ax.legend(loc="center right", frameon=False)
    fig.savefig(path, metadata={"Date": None})
    plt.close(fig)
    if path.suffix.lower() == ".svg":
        svg = path.read_text(encoding="utf-8")
        path.write_text("".join(line.rstrip() + "\n" for line in svg.splitlines()), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", type=Path, help="write the explanatory SVG with Matplotlib")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Replay requires active assertions. Run Python without -O.")
    ctx.prec = PRECISION
    sites, fixed, laplacian, identity, pole_floor = graph()
    rows, moments, numerator, denominator = spectrum(laplacian, identity, fixed)
    gibbs = certify_gibbs(rows)
    ckm = certify_ckm(pole_floor, gibbs)
    document = {
        "precision_bits": PRECISION,
        "shell_norm_squared": 867,
        "edge_square_cutoff": 804,
        "sites": sites,
        "edges": 135,
        "transposition_fixed_sites": [sites[i] for i in fixed],
        "pole_floor_attained_by_filter": str(pole_floor),
        "fixed_trace_moments": [int(moment) for moment in moments],
        "resolvent_numerator_ascending": [int(c) for c in numerator.coeffs()],
        "resolvent_denominator_ascending": [int(c) for c in denominator.coeffs()],
        "spectrum_bound_denominator": 10**15,
        "spectrum": [
            {"eigenvalue_outer": rational_outer(value), "multiplicity": multiplicity,
             "fixed_site_trace_outer": rational_outer(trace)}
            for value, multiplicity, trace in rows
        ],
        "gibbs": gibbs,
        "ckm_source": {"commit": "36736632af80a26dfe64c6f1f6afc800a1fa08c7",
                       "file": CKM_INPUT, "sha256": CKM_SHA256},
        "ckm": ckm,
    }
    if args.figure:
        plot(rows, ckm, gibbs, args.figure)
    print(json.dumps(document, indent=2))


if __name__ == "__main__":
    main()
