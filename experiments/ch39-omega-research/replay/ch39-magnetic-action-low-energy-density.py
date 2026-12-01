"""Replay the equal-weight square action on the original unit-charge Wilson torus."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq


ROOT = Path(__file__).resolve().parent
SOURCES = {
    "ch39-fifth-root-index-torus.py":
        "78c5376530238712db750bb159a6d01de3422c4ad34ac2d91778df73b185f5e5",
    "ch39-prime-response-magnetic-fourth-moment.py":
        "78852e40841d0e7a86c9182ffae36250544602162fa4d397093ea292e8afc4b0",
    "ch39-four-high-magnetic-targets.py":
        "68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045",
}
WITNESSES = (78596, 91038, 99596)
FREE_GAP_LOWER = Fraction(71, 500)


def load(filename):
    source = ROOT / filename
    assert sha256(source.read_bytes()).hexdigest() == SOURCES[filename], filename
    return run_path(str(source))


def ball(value):
    value = Fraction(value)
    return arb(fmpq(value.numerator, value.denominator))


def clock_arithmetic():
    # Different quadratic fields and nonintegral traces certify the
    # multiplicative-independence argument in the accompanying proof.
    real_numerators = (745, 505, 465)
    radicands = [867**2 - v**2 for v in real_numerators]
    assert radicands == [196664, 496664, 535464]
    assert all((2 * v) % 867 for v in real_numerators)
    assert all(isqrt(a * b)**2 < a * b for a, b in combinations(radicands, 2))
    return radicands


def action_coefficients(faces, magnetic):
    counts = {(a, b): count for a, b, count in faces}
    axis_a, axis_b = counts[1, 0], counts[0, 1]
    assert (axis_a, axis_b) == (185, 119)
    assert counts[0, 0] == 284220

    m00 = sum(count * a*a for a, b, count in faces)
    m01 = sum(count * a*b for a, b, count in faces)
    m11 = sum(count * b*b for a, b, count in faces)
    determinant = m00*m11 - m01*m01
    assert (m00, m01, m11, determinant) == (4254, 18, 2248, 9562668)
    quartic = [
        sum(count * a**(4-j) * b**j for a, b, count in faces)
        for j in range(5)
    ]
    assert quartic == [30666, 90, 966, 162, 9544]

    def dual_square(a, b):
        return Fraction(m11*a*a - 2*m01*a*b + m00*b*b, determinant)

    dual_faces = [(dual_square(a, b), count) for a, b, count in faces]
    max_dual_face = max(value for value, _ in dual_faces)
    quadratic_factor = sum(count * value**2 for value, count in dual_faces) / 16
    assert max_dual_face == Fraction(6381, 1593778)
    assert quadratic_factor == Fraction(3605173637, 15240769879704)
    assert 4 * max_dual_face < 1
    max_axis_face = max(Fraction(a*a, axis_a) + Fraction(b*b, axis_b)
                        for a, b, _ in faces)
    assert max_axis_face == Fraction(1811, 22015)
    assert 5 * max_axis_face < 1 and arb.pi()**2 < 10

    edges, sites = magnetic["closed"]["paths"]()
    incident = defaultdict(lambda: [0, 0])
    for (site, step), (a, b) in edges.items():
        neighbor = magnetic["shift"](site, magnetic["STEPS"][step])
        for endpoint in (site, neighbor):
            incident[endpoint][0] += abs(a)
            incident[endpoint][1] += abs(b)
    assert set(incident) == set(sites)
    max_dual_row = max(dual_square(a, -b) for a, b in incident.values())
    assert max_dual_row == Fraction(241613, 4781334)
    perturbation_squared_per_action = Fraction(19, 20)**2 * Fraction(24, 11) * max_dual_row
    threshold = Fraction(1, 5)
    perturbed_gap_lower = Fraction(1, 2000)
    assert perturbation_squared_per_action * threshold < (FREE_GAP_LOWER - perturbed_gap_lower)**2
    assert Fraction(4, 5) < Fraction(9, 10)**2
    leading = 1 / (2 * arb.pi() * arb(determinant).sqrt())
    return {
        "hessian_without_2pi_squared": [[m00, m01], [m01, m11]],
        "hessian_determinant_without_2pi_fourth": determinant,
        "quartic_power_sums": quartic,
        "unit_axis_counts": [axis_a, axis_b],
        "max_face_dual_square": str(max_dual_face),
        "max_incident_dual_square_bound": str(max_dual_row),
        "max_axis_face_square_bound": str(max_axis_face),
        "perturbation_squared_per_action": str(perturbation_squared_per_action),
        "closed_index_zero_threshold": str(threshold),
        "free_gap_lower": str(FREE_GAP_LOWER),
        "perturbed_gap_lower": str(perturbed_gap_lower),
        "density_leading_decimal": leading.str(24),
        "density_quadratic_over_leading": str(quadratic_factor),
        "density_quadratic_decimal": (leading * ball(quadratic_factor)).str(24),
        "density_cubic_error_over_leading_upper": str(Fraction(19, 45) * max_dual_face**2),
        "density_expansion_epsilon_upper": "1",
    }


def free_gap(magnetic):
    period = magnetic["N"]
    roots = magnetic["powers"](magnetic["primitive13"](), period)
    assert period == 13
    cutoff_squared = ball(FREE_GAP_LOWER)**2
    for momentum in product(range(period), repeat=4):
        unit = [roots[j % period] for j in (*momentum, -sum(momentum))]
        scalar = arb(61)/40 - sum(z.real for z in unit)
        sines = [z.imag for z in unit]
        total = sum(sines)
        square = scalar*scalar + sum(v*v for v in sines) - total*total/5
        assert square > cutoff_squared, momentum
    return period**4


def witness_actions(faces, clocks, heights):
    rows = []
    values = {}
    for index in WITNESSES:
        _, proof = heights["certify_height"](index, lambda d: (1 - arb(d)/1734).acos())
        left, right = proof["guard_ticks_over_2_to_24"]
        height_scale = heights["HEIGHT_SCALE"]
        height_box = (arb(left)/height_scale).union(arb(right)/height_scale)
        u, v = (speed * height_box for speed in clocks)
        action = arb(0)
        for a, b, count in faces:
            if a or b:
                sine = ((a*u + b*v)/2).sin()
                action += 2 * count * sine * sine
        scale = 10**5
        lo = int((scale * action.lower()).floor().unique_fmpz())
        hi = int((scale * action.upper()).ceil().unique_fmpz())
        assert ball(Fraction(lo, scale)) < action < ball(Fraction(hi, scale))
        assert action > 2000
        values[index] = action
        rows.append({
            "index": index,
            "height_guard_ticks_over_2_to_24": [left, right],
            "height_counts": proof["counts"],
            "action_endpoints_e5": [lo, hi],
        })
    assert values[99596] < values[78596] < values[91038]
    return rows


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    ctx.prec, ctx.threads = 192, 1
    magnetic = load("ch39-fifth-root-index-torus.py")
    fourth = load("ch39-prime-response-magnetic-fourth-moment.py")
    heights = load("ch39-four-high-magnetic-targets.py")
    square_data, _, _ = fourth["square_replay"](magnetic)
    fourth["spin_replay"](magnetic)
    trace_factor = -8 * fourth["SQUARE_SPIN"]
    assert trace_factor == Fraction(58, 25)
    faces = square_data["square_address_counts"]
    coefficients = action_coefficients(faces, magnetic)
    print(json.dumps({
        "edge_sha256": square_data["edge_sha256"],
        "faces": sum(count for _, _, count in faces),
        "face_address_counts": faces,
        "fourth_trace_difference_per_action": str(trace_factor),
        "clock_quadratic_radicands": clock_arithmetic(),
        "free_fibers_checked": free_gap(magnetic),
        **coefficients,
        "witnesses": witness_actions(faces, fourth["clocks"](), heights),
    }, sort_keys=True))


if __name__ == "__main__":
    main()
