"""Certify the positive-ordinate mean of the directed cubic CKM invariant."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from subprocess import check_output

from flint import __FLINT_VERSION__, __version__, acb, acb_mat, arb, ctx

ROOT = "experiments/ch39-omega-research/standalone"
HIGGS = "44565c709255232978daa86b7b553019b312918c"
WINDOW = "31a3360bbac4e72767b4f10b344f66482c8b2904"
SOURCES = (
    (HIGGS, "ch39-cubic-shell-higgs-yukawa", "dbb30d657118c4caa0b26cd5a7e8e1c37ca35638b9d9118249a3fafd18e25c13"),
    (WINDOW, "ch39-grounded-site-prime19-window", "c639aeee3ba283888c7df7c432c7071c7aa9f5ba9f679fc17bf3b5811728d0ba"),
)
QUARKS = {"up": -4, "down": 2}
CHARGES = (1, *QUARKS.values())
PLACES = 25


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def pinned_namespace(repo, pin, lab, digest):
    path = f"{ROOT}/{lab}/replay.py"
    data = check_output(["git", "-C", str(repo), "show", f"{pin}:{path}"])
    require(sha256(data).hexdigest() == digest, f"Source digest for {path}")
    namespace = {"__name__": lab}
    exec(compile(data, path, "exec"), namespace)
    return namespace


def enclose(value, places=PLACES):
    require(value.is_finite(), "Nonfinite certificate entry")
    scaled = value * 10**places
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def sign(value):
    return "+" if value > 0 else "-" if value < 0 else "?"


def hopping_coefficients(edges, degrees, basis, adjoint):
    """Compress each clock monomial once, with destination-row transport."""
    n = basis.nrows()
    diagonal = acb_mat(n, n)
    for i in range(n):
        diagonal[i, i] = degrees[i]
    coefficients = {}
    for q in CHARGES:
        terms = {(0, 0): diagonal + acb_mat(n, n)}
        for (i, j), (a, b, (u, v)) in edges.items():
            address = (q*a, q*b)
            if address not in terms:
                terms[address] = acb_mat(n, n)
            berry = acb(u, arb(3).sqrt() * v) / arb(u*u + 3*v*v).sqrt()
            terms[address][j, i] = -(berry**q)
        coefficients[q] = {powers: adjoint(basis) * term * basis
                           for powers, term in terms.items()}
    return coefficients


def evaluate(coefficients, phases):
    return {q: sum((term * phases[key] for key, term in terms.items()), acb_mat(6, 6))
            for q, terms in coefficients.items()}


def quark_data(higgs, positive, negative, source, verify_symmetry=None):
    pieces = higgs["pieces"]
    blocks, mirror = {}, {}
    for q in CHARGES:
        blocks[q] = positive[q]**3 - negative[q]**3
        values = higgs["spectrum"](blocks[q])
        require(values[2] < 0 < values[3], f"Signature for charge {q}")
        blocks[q] = (blocks[q], values)
        if verify_symmetry is not None:
            s = verify_symmetry
            difference = negative[q] - s * positive[q].conjugate() * higgs["adjoint"](s)
            require(difference.contains(acb_mat(6, 6)), f"Reflected hop for charge {q}")
    for sector, q in QUARKS.items():
        mirror[sector] = (pieces(positive[1].transpose(), positive[q], source)[-1]
                          - pieces(negative[1].transpose(), negative[q], source)[-1])
    return blocks, mirror


def jarlskog(higgs, blocks, vertices):
    frames = {q: higgs["positive_frame"](*data) for q, data in blocks.items()}
    projectors = {}
    for sector, q in QUARKS.items():
        y = frames[1].transpose() * vertices[sector] * frames[q]
        k = y.conjugate() * y.transpose()
        values = higgs["spectrum"](k)
        projectors[sector] = [higgs["spectral_projector"](k, values, i) for i in (0, 1)]
    u, c = projectors["up"]
    d, s = projectors["down"]
    j = (u*d*c*s).trace().imag
    require(abs(j) < arb(1)/10, "Jarlskog bound")
    return j


def all_choice_witness(higgs, blocks, vertices):
    """Check every triple of eigenlines, independent of spectral ordering."""
    alternatives = {}
    for q, (d, values) in blocks.items():
        lines = [higgs["spectral_projector"](d, values, i) for i in range(6)]
        alternatives[q] = [
            sum((lines[i] for i in indices), acb_mat(6, 6))
            for indices in combinations(range(6), 3)
        ]
    result = {}
    for sector, q in QUARKS.items():
        w = vertices[sector]
        smallest = None
        checked = 0
        for right in alternatives[q]:
            raw = w.conjugate() * right.conjugate() * w.transpose()
            for left in alternatives[1]:
                k = left * raw * left
                k2 = k*k
                e1 = k.trace().real
                e2 = (e1**2 - k2.trace().real)/2
                e3 = (e1**3 - 3*e1*k2.trace().real + 2*(k2*k).trace().real)/6
                disc = (e1**2*e2**2 - 4*e2**3 - 4*e1**3*e3
                        - 27*e3**2 + 18*e1*e2*e3)
                require(disc > 0, f"Mass discriminant for {sector}, choice {checked+1}")
                bound = disc.lower()
                smallest = bound if smallest is None or bound < smallest else smallest
                checked += 1
        result[sector] = {"choices": checked, "discriminant_strictly_greater_than":
                          enclose(smallest)[0]}
    return result


def zero_boxes(cutoffs):
    zeros = acb.zeta_zeros(1, max(cutoffs.values()) + 1)
    heights = [z.imag for z in zeros]
    require(len(heights) == max(cutoffs.values()) + 1, "Ordinate count")
    require(all(z.real == arb(1)/2 and z.imag.is_finite() for z in zeros), "Line boxes")
    require(14 < heights[0] < 15 and
            all(a < b for a, b in zip(heights, heights[1:])), "Disjoint ordered zeros")
    for t, n in cutoffs.items():
        require(arb(t).zeta_nzeros() == n and heights[n-1] < t < heights[n],
                f"Full-strip exhaustion at {t}")
    return heights[:-1]


def compute(repo, bits):
    ctx.prec = bits
    require(__version__ == "0.9.0" and __FLINT_VERSION__ == "3.6.0", "FLINT version")
    higgs, window = [pinned_namespace(repo, *row) for row in SOURCES]
    edges, degrees, symmetry, basis, _, source = higgs["shell_inputs"](repo)
    coefficients = hopping_coefficients(edges, degrees, basis, higgs["adjoint"])
    keys = set().union(*(terms.keys() for terms in coefficients.values()))
    ref = (1 - arb(244)/1734).acos()
    alpha, beta = [(1 - arb(d)/1734).acos() - ref for d in (724, 804)]
    frequencies = {(a, b): a*alpha + b*beta for a, b in keys}
    # The extra dyadic cutoff resolves the sign with a certified positive tail mass.
    cutoffs = {**window["CUTOFFS"], 16384: 17905}
    height_by_count = {n: t for t, n in cutoffs.items()}
    selected = {1, 2, 3, 5, 19, 20, 35, 100, 609, *height_by_count}
    heights = zero_boxes(cutoffs)
    sums = {name: arb(0) for name in ("unweighted", "weighted", "window", "oriented")}
    signs = {name: [] for name in ("individual", "unweighted", "weighted")}
    prefixes, first = {}, {}
    rate = arb(window["PRIME"]).log()
    for i, height in enumerate(heights, 1):
        phases = {key: acb(0, height * freq).exp() for key, freq in frequencies.items()}
        positive = evaluate(coefficients, phases)
        negative = evaluate(coefficients, {key: phase.conjugate() for key, phase in phases.items()})
        blocks, vertices = quark_data(higgs, positive, negative, source,
                                     symmetry if i <= 2 else None)
        j = jarlskog(higgs, blocks, vertices)
        if i <= 2:
            for q in CHARGES:
                for h, fast in ((height, positive[q]), (-height, negative[q])):
                    original = higgs["adjoint"](basis) * higgs["hopping"](edges, degrees, q, h) * basis
                    require((original-fast).contains(acb_mat(6, 6)), "Original hop comparison")
            reflected = jarlskog(
                higgs, {q: (-d, [-v for v in reversed(vals)]) for q, (d, vals) in blocks.items()},
                {sector: -w for sector, w in vertices.items()},
            )
            require((j+reflected).contains(0) and {sign(j), sign(reflected)} == {"+", "-"},
                    "Reflection reversal")
            first[str(i)] = {"height": enclose(height), "J_positive": enclose(j),
                             "J_reflected": enclose(reflected)}
        if i == 1:
            witness = all_choice_witness(higgs, blocks, vertices)
        w = window["window"](height)
        require(w > 0, f"Positive window weight at zero {i}")
        sums["unweighted"] += j
        sums["weighted"] += w*j
        sums["window"] += w
        sums["oriented"] += w*j*(rate*height).sin()
        signs["individual"].append(sign(j))
        signs["unweighted"].append(sign(sums["unweighted"]))
        signs["weighted"].append(sign(sums["weighted"]))
        if i in selected:
            prefixes[str(i)] = {
                "height_cutoff": height_by_count.get(i),
                "unweighted_mean": enclose(sums["unweighted"]/i),
                "W_mean": enclose(sums["weighted"]/sums["window"]),
                "W_sine_J_mean": enclose(sums["oriented"]/sums["window"]),
                "W_mass": enclose(sums["window"]),
            }
    require(all("?" not in values for values in signs.values()), "Unresolved finite sign")
    _, terms, _ = window["explicit_formula"](rate)
    line_tail = window["ball"](window["real_tail"](window["LINE_HEIGHT"]))
    missing_mass = (terms["complex_point_window_sum"] + 3*line_tail)/2 - sums["window"]
    require(missing_mass > 0, "Positive upper bound for missing W mass")
    tail_units = enclose(missing_mass, places=12)[1]
    tail = arb(tail_units)/10**12
    total_mass = sums["window"] + arb(tail/2, tail/2)
    infinite_weighted = (sums["weighted"] + arb(0, tail/10))/total_mass
    infinite_oriented = (sums["oriented"] + arb(0, tail/10))/total_mass
    require(infinite_weighted < 0 < infinite_oriented, "Infinite W signs")
    return {
        "pins": {"higgs": HIGGS, "window": WINDOW},
        "decimal_places": PLACES,
        "charge_left_u_right_d_right": [1, -4, 2],
        "domain_discriminants_at_first_zero": witness,
        "first_two_zeros": first,
        "prefixes": prefixes,
        "infinite_fixed_W": {
            "finite_line_verification_height": window["LINE_HEIGHT"],
            "omitted_positive_W_mass_upper_units_1e_minus_12": tail_units,
            "mean": enclose(infinite_weighted, places=15),
            "sine_J_mean": enclose(infinite_oriented, places=15),
            "means_decimal_places": 15,
        },
        "signs_indexed_from_one": {name: "".join(values) for name, values in signs.items()},
        "sign_totals": {name: dict(Counter(values)) for name, values in signs.items()},
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions in the pinned replay must remain enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--bits", type=int, default=256)
    args = parser.parse_args()
    print(json.dumps(compute(args.repo, args.bits), indent=2, allow_nan=False))
