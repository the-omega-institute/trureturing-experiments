"""Certify the two gauge projections for the fixed cubic and its affine leading law."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

from flint import acb, acb_mat, arb, ctx

RAW = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
RESEARCH = "experiments/ch39-omega-research"
SOURCE = "de55a9686a50625afd4bd8f6bf9575b09f3d7bc6"
SOURCE_DIR = "standalone/ch39-signed-gauge-physical-all-ordinates"
ZEROS = (SOURCE, f"{SOURCE_DIR}/zeros.py",
         "aa3a04f88e0d4fe3212be35898480a8f5e8283f8643ec038e92104faaac6546f")
ORDINATE_DIGEST = "31d24576fafc1c4c891dd296b34c94d2c987f46520e2a2a616c294eaa1ec9000"
ANCHOR = (
    "dddd962e13793d2321c3d68979c9350863ba709d",
    "standalone/ch39-cubic-absolute-gauge-masses/replay.py",
    "034428295026b7db4238e39c7e45c41502af930bc3b766c1bc2e0478b3ff4579",
)
WINDOW = (
    "48eca43c1ecb0f793d7bcca4fc68da3d6d388a71",
    "standalone/ch39-prime-window-regge/certificate.json",
    "310bce5f463c14316e937fa085b14020b5307cc449152be2f639873e351dd9ab",
)
CHARGES = (-4, 6, 1)
BARE_CAP = Fraction("1.00000044")
SHIFT = Fraction(1823, 60)
# A, multiplier of b - BARE_CAP, strict finite margin bound.
PROJECTIONS = ((0, Fraction("0.77"), Fraction("1.9476")),
               (1, Fraction("1.3"), Fraction("1.3527")))


def read_pin(pin, directory):
    commit, path, digest = pin
    if directory is None:
        with urlopen(f"{RAW}/{commit}/{RESEARCH}/{path}", timeout=30) as response:
            raw = response.read()
    else:
        raw = (directory / commit / path).read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Source digest mismatch for {commit}:{path}")
    return raw


def load(pin, directory):
    path = pin[1]
    namespace = {"__name__": "_pinned_source", "__file__": path}
    exec(compile(read_pin(pin, directory), path, "exec"), namespace)
    return namespace


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def enclosure(value, places=8):
    scale = 10**places
    return [int((value.lower() * scale).floor().unique_fmpz()),
            int((value.upper() * scale).ceil().unique_fmpz())]


def krylov_det(a, b, identity):
    shifted = a - 15 * identity
    u = acb_mat([[int(i == 2), (a - b)[i, 2]] for i in range(6)])
    shifted_u = shifted * u
    shifted_twice_u = shifted * shifted_u
    return acb_mat([
        [block[i, j] for block in (u, shifted_u, shifted_twice_u) for j in (0, 1)]
        for i in range(6)
    ]).det()


def certify(pins):
    zeros = load(ZEROS, pins)
    anchor = load(ANCHOR, pins)
    selector = load(anchor["SELECTOR"], pins)
    joint = load(anchor["JOINT"], pins)
    sources = {key: load(pin, pins) for key, pin in joint["PINS"].items()}
    gauge = joint["Gauge"](sources)
    assert CHARGES == anchor["CHARGES"]
    assert sources["light"]["GAUGE_INPUTS"] == tuple(
        map(Fraction, ("0.467453", "0.63811", "1.0583"))
    )
    window = json.loads(read_pin(WINDOW, pins))
    induced_cap = window["model"]["absolute_induced_Newton_cap_enclosure"][1]
    assert Fraction(induced_cap, 10**15) < BARE_CAP - 1

    geometry = selector["shell"]()
    terms = {q: selector["orbit_terms"](geometry, q) for q in CHARGES}
    _, quadratic, linear = selector["selector"](terms)

    def limits(height):
        u = 1 - Fraction(2, 4 * height**2 + 1)
        epsilon = gauge.epsilon_at(u).union(gauge.epsilon[1])
        v, g, _, _, _, r, sigma = anchor["matching_inputs"](
            gauge, epsilon, joint["L"], joint["W"]
        )
        assert v > 1000 and g > 0
        bare_factor = 4 * arb.pi() / (3 * arb(5).sqrt()) * (v / (arb("1.22089e19") * g))**2
        mass_cap = ((4 * arb.pi()).sqrt() * v / 1000).log()
        targets = [r + ball(A + Fraction(23, 67)) * sigma for A, _, _ in PROJECTIONS]
        return targets, bare_factor, mass_cap, r, sigma

    height = zeros["HEIGHT"]
    targets, bare_factor, _, r, sigma = limits(14)
    tail_targets, tail_factor, tail_mass_cap, tail_r, tail_sigma = limits(height)
    bare_at_cutoff = tail_factor * (height**2 + ball(SHIFT))
    tail_margins = [
        target - tail_mass_cap + ball(slope) * (bare_at_cutoff - ball(BARE_CAP))
        for target, (_, slope, _) in zip(tail_targets, PROJECTIONS, strict=True)
    ]

    coefficient_bounds = [ball(bound).exp() for _, _, bound in PROJECTIONS]
    triangle_sum = 2 / coefficient_bounds[0] + 1 / coefficient_bounds[1]
    defect = 1 - triangle_sum
    affine_projection_gap = -triangle_sum.log()
    assert defect > ball("0.4562268")
    assert affine_projection_gap > ball("0.6092")
    assert all(margin > affine_projection_gap for margin in tail_margins)
    projection_vectors = [
        [Fraction(l, 804) - (A + Fraction(23, 67)) * Fraction(w, 12)
         for l, w in zip(joint["L"], joint["W"], strict=True)]
        for A, _, _ in PROJECTIONS
    ]
    max_projection_norm = max(sum(map(abs, row)) for row in projection_vectors)
    component_gap = affine_projection_gap / ball(max_projection_norm)
    assert component_gap > ball("0.26109")

    identity = acb_mat([[int(i == j) for j in range(6)] for i in range(6)])
    theta = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    frequencies = [angle - theta[0] for angle in theta[1:]]
    ordinates = sha256()
    minima = [None] * len(PROJECTIONS)
    minimum_upper = [None] * len(PROJECTIONS)
    block_minima = []
    checked = 0
    for first, rows in zeros["ordinate_blocks"]():
        assert first == checked + 1
        ordinates.update((json.dumps([first, rows], separators=(",", ":")) + "\n").encode("ascii"))
        block = [None] * len(PROJECTIONS)
        for ordinal, endpoints in enumerate(rows, start=first):
            gamma = zeros["height_box"](*endpoints)
            assert gamma > 14
            bare = bare_factor * (gamma**2 + ball(SHIFT))
            logs = []
            for q, sector in terms.items():
                z, w = (acb(0, q * gamma * frequency).exp() for frequency in frequencies)
                a, b = selector["matrices"](sector, z, w)
                determinant = abs(krylov_det(a, b, identity))
                assert determinant > 0, (ordinal, q, determinant)
                if ordinal in (1, 4847, zeros["COUNT"]):
                    comparison = a*a*a - b*b*b + quadratic*(a*a - b*b) + linear*(a-b)
                    assert (-comparison.det().real - determinant**2).contains(0)
                logs.append(determinant.log() / 3)
            x, e, c = logs
            for i, (A, slope, bound) in enumerate(PROJECTIONS):
                f = x - A*e - (1-A)*c
                margin = targets[i] - f + ball(slope) * (bare - ball(BARE_CAP))
                assert margin > ball(bound), (ordinal, A, margin)
                if minima[i] is None or margin.lower() < minima[i][1].lower():
                    minima[i] = (ordinal, margin)
                if minimum_upper[i] is None or margin.upper() < minimum_upper[i]:
                    minimum_upper[i] = margin.upper()
                if block[i] is None or margin.lower() < block[i][1].lower():
                    block[i] = (ordinal, margin)
        checked += len(rows)
        block_minima.append([first, checked, [[ordinal, enclosure(margin)]
                                              for ordinal, margin in block]])

    assert checked == zeros["COUNT"]
    assert ordinates.hexdigest() == ORDINATE_DIGEST
    return {
        "evidence": "conditional written proof and directed interval certificate",
        "cutoff_height": height,
        "full_strip_positive_zero_count": checked,
        "regenerated_ordinate_jsonl_sha256": ordinates.hexdigest(),
        "bare_mean_cap": str(BARE_CAP),
        "cubic_quadratic_and_linear_ticks_1e-8": [enclosure(quadratic), enclosure(linear)],
        "r_and_sigma_ticks_1e-8": [enclosure(r), enclosure(sigma)],
        "tail_r_and_sigma_ticks_1e-8": [enclosure(tail_r), enclosure(tail_sigma)],
        "tail_b_factor_times_cutoff_squared_plus_shift_ticks_1e-8": enclosure(bare_at_cutoff),
        "tail_mass_log_cap_enclosure_ticks_1e-8": enclosure(tail_mass_cap),
        "projections": [
            {
                "A": A,
                "gauge_projection_vector": list(map(str, projection_vectors[i])),
                "slope": str(slope),
                "strict_finite_margin_lower_bound": str(bound),
                "finite_minimum_ticks_1e-8": enclosure(
                    minima[i][1].lower().union(minimum_upper[i])
                ),
                "minimum_lower_endpoint_ordinal": minima[i][0],
                "minimum_lower_endpoint_witness_ticks_1e-8": enclosure(minima[i][1]),
                "tail_margin_using_cutoff_ticks_1e-8": enclosure(tail_margins[i]),
                "coefficient_ratio_lower_bound_ticks_1e-8": enclosure(coefficient_bounds[i]),
            }
            for i, (A, slope, bound) in enumerate(PROJECTIONS)
        ],
        "blocks_first_last_and_projection_witnesses": block_minima,
        "triangle_sum_from_ratio_bounds_ticks_1e-8": enclosure(triangle_sum),
        "affine_defect_lower_bound_ticks_1e-8": enclosure(defect),
        "affine_mean_projection_gap_lower_bound_ticks_1e-8": enclosure(affine_projection_gap),
        "affine_mean_component_gap_lower_bound_ticks_1e-8": enclosure(component_gap),
        "original_unification_questions_solved": 0,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="offline inputs under <commit>/<research-relative path>")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    print(json.dumps(certify(args.pins), indent=2))


if __name__ == "__main__":
    main()
