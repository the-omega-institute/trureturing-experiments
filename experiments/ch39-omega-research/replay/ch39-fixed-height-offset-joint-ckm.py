#!/usr/bin/env python3
"""Directed finite certificate for one fixed rational height-offset kernel."""
import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat, ctx

ROOT = Path(__file__).resolve().parent
INPUTS = {
    "ch39-adjacent-zero-coherent-kernel.json": "81ea7205d11d4aef08f6826823d78c2089c2a0a0a5ef585c82398881259e4d6a",
    "ch39-shared-strength-ckm.json": "ae0306effe1404d65b809cf02d9fe65b0e49a760c630d16d5b790bdb24e1c764",
    "ch39-nineteen-state-zero-occupations.py": "5ced0306f1a4a25eceb1a3d7ce5587498b2a0f174cbd50b12a8436032c617ec8",
}
OFFSETS = (-3, -1, 0, 2, 4)
NUMERATORS = (64449648, 249124510, 81285619, 89579388, 515560835)
DENOMINATOR = 10**9
CASES = (
    (9246927185, 29, 443, "0.935276843575203370"),
    (17407131733, 31, 389, "0.981410922658814822"),
)
PHASE_RADIUS = Fraction(1, 10**6)  # turns
GAP = Fraction(1, 10**5)          # ordinate units
BOX = (("0.22622", "0.22786"), ("0.04233", "0.04317"),
       ("0.00369", "0.00385"), ("1.116", "1.162"),
       ("0.000396", "0.000404"))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rational(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def pinned(name):
    path = ROOT / name
    require(sha256(path.read_bytes()).hexdigest() == INPUTS[name], name)
    return path


def dyadic(pair):
    return arb(pair[0]) * arb(2)**pair[1]


def interval(center, radius):
    return (center - radius).union(center + radius)


def outward(value):
    scale = 10**18
    return [int((value * scale).lower().floor().unique_fmpz()),
            int((value * scale).upper().ceil().unique_fmpz())]


def complex_bounds(value):
    return [outward(value.real), outward(value.imag)]


def readout(source_phase, coherence, p, q, read):
    # The common source phase acts on the three rows by a diagonal unitary.
    alpha = 1 / arb(p).sqrt()
    beta = acb(0, -2 * arb.pi() * source_phase).exp() / arb(q).sqrt()
    source = acb_mat([[alpha**j, beta**j] for j in (2, 1, 0)])
    x = rational(Fraction(1, 24)).sqrt()
    require(abs(coherence) < 1, "positive definite two-source kernel")
    kernel = acb_mat([[x*x, x*coherence], [x*coherence.conjugate(), 1]])
    h = source * kernel * source.conjugate().transpose()
    trace = sum(h[i, i].real for i in range(3))
    # Cauchy–Binet gives the product of the two positive eigenvalues.
    determinant = sum(abs(source[i, 0]*source[j, 1] -
                          source[j, 0]*source[i, 1])**2
                      for i in range(3) for j in range(i))
    product = x*x * (1 - abs(coherence)**2) * determinant
    require(product > 0 and trace > 0, "two positive eigenvalues")
    high = (trace + (trace**2 - 4*product).sqrt()) / 2
    low = product / high
    light = [arb(1), abs(alpha + beta)**2, abs(alpha*beta)**2]
    light = [value / sum(light) for value in light]
    angles, jarlskog, _ = read(h, low, high, light)
    require(len(angles) == 4 and jarlskog > 0, "positive CP branch")
    values = [*angles, low/high]
    margins = []
    for value, (lo, hi) in zip(values, BOX, strict=True):
        lower = value - rational(lo)
        upper = rational(hi) - value
        require(lower > 0 and upper > 0, "strict physical readout window")
        margins.append([outward(lower)[0], outward(upper)[0]])
    return {"readouts": list(map(outward, values)),
            "margin_lower_upper": margins, "J": outward(jarlskog),
            "normalized_eigenvalues": [outward(arb(0)), outward(low/high), outward(arb(1))]}


def main():
    ctx.prec, ctx.threads = 192, 1
    require(sum(NUMERATORS) == DENOMINATOR and min(NUMERATORS) > 0, "probability")
    weights = [arb(w)/DENOMINATOR for w in NUMERATORS]
    anchors = json.loads(pinned("ch39-adjacent-zero-coherent-kernel.json").read_text())["results"]
    targets = json.loads(pinned("ch39-shared-strength-ckm.json").read_text())["anchors"]
    read = run_path(str(pinned("ch39-nineteen-state-zero-occupations.py")))["readout"]
    rows, vertices = [], []
    for case, anchor, target in zip(CASES, anchors, targets, strict=True):
        n, p, q, center_text = case
        require((anchor["ordinal"], anchor["p"], anchor["q"]) == (n, p, q),
                "published anchor identity")
        require(target["ordinal"] == n and target["primes"] == [p, q],
                "published target identity")
        central = next(z for z in anchor["zeros"] if z["offset"] == 0)
        require(central["ordinal"] == n, "indexed anchor")
        lo, hi = map(dyadic, central["height_dyadic_bounds"])
        frequency = (arb(q)/p).log()
        turns = lo.union(hi)*frequency/(2*arb.pi())
        winding = int(turns.floor().unique_fmpz())
        reference = turns - winding
        center = rational(center_text)
        radius = rational(PHASE_RADIUS)
        require(center-radius < reference < center+radius, "published phase in inner box")
        phases = [acb(0, frequency*tau).exp() for tau in OFFSETS]
        vertices.extend([[z.real for z in phases], [z.imag for z in phases]])
        coherence = sum(w*z for w, z in zip(weights, phases, strict=True))
        target_bounds = target["shared_strength_root"]["C"]
        target_balls = [(arb(a)/10**18).union(arb(b)/10**18) for a,b in target_bounds]
        target_error = abs(coherence - acb(*target_balls))
        require(target_error < rational("0.000000001"), "rounded simplex target")
        # Nearest distance <= GAP/2. The zero offset is exact.
        error = (1 - weights[2])*frequency*rational(GAP)/2
        deviation = interval(arb(0), error)
        robust_coherence = coherence + acb(deviation, deviation)
        rows.append({
            "ordinal_reference": n, "primes": [p,q], "phase_center_turns": center_text,
            "reference_phase_turns": outward(reference),
            "phase_box_turns": outward(interval(center, radius)),
            "log_ratio": outward(frequency), "vertices": list(map(complex_bounds, phases)),
            "C": complex_bounds(coherence), "C_target_error_upper": outward(target_error)[1],
            "C_actual_error_upper": outward(error)[1],
            "ideal_at_reference": readout(reference, coherence, p, q, read),
            "uniform_actual": readout(interval(center, radius), robust_coherence, p, q, read),
        })
    determinant = arb_mat(vertices + [[arb(1)]*len(OFFSETS)]).det()
    require(not determinant.contains(0), "affinely independent five vertices")
    phase_density = (2*PHASE_RADIUS)**2
    gauge_area = Fraction(147, 25_000_000_000_000)
    result = {
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "input_sha256": INPUTS, "precision_bits": ctx.prec, "bounds_denominator": 10**18,
        "offsets": OFFSETS, "weights_numerators": NUMERATORS,
        "weights_denominator": DENOMINATOR, "x_squared": "1/24",
        "phase_radius_turns": str(PHASE_RADIUS), "local_max_gap": str(GAP),
        "readout_box": BOX, "simplex_determinant": outward(determinant),
        "anchors": rows, "flavor_density_lower": str(phase_density),
        "gauge_window_area": str(gauge_area),
        "joint_density_lower": str(phase_density*gauge_area),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
