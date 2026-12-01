"""Certify meeting energies and couplings for thirteen identical clock-character rules."""

from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


ROOT = Path(__file__).resolve().parent
SOURCES = {
    "one-doubled-replica-full-feedback": "0689c10a31cc43f04d367dea58a6cb18b75d6de24db1701c300ca2a3260a937b",
    "four-high-magnetic-targets": "68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045",
    "free-reference-chiral-gauge": "8a28264ba1ac774c36c95e29b42bedf97e4ac44206c243600fefb1cd2c0b54c5",
    "refined-340-gauge": "c9d4be61dd8cdafc764999419e6722ee4bfb495d0ebb6b7a8f2d196d33657acc",
    "light-yukawa-full-magnetic-rectangles": "bc4cf51fffac80a062daf363561473ba775498501b47d489771d5343cc81a250",
    "light-yukawa-magnetic-targets": "eb962ae1bfddc446e89c88b872428d2b1bc3801f79dfd2e2baf3fcb92bc4bbfc",
    "flavour-symmetry-gap": "bfc33ba61b9a55088cdb2018405986e2f63d34ba9969fd3f66289afdff4f6990",
}
BOXES = [
    (78596, ("-0.420", "-0.401"), ("28.22", "28.56")),
    (91038, ("-0.427", "-0.407"), ("28.32", "28.66")),
    (99596, ("-0.445", "-0.424"), ("28.52", "28.86")),
]


def checked(name):
    source = ROOT / f"ch39-{name}.py"
    assert sha256(source.read_bytes()).hexdigest() == SOURCES[name], name
    return run_path(str(source))


def doubled_spectra(model, gauge, height):
    phases = {key: value**2 for key, value in model["phases"](height).items()}
    return gauge.charged["phase_spectra"](model, phases, radius_text="1e-12")


def fixed_point_image(tables, box, strength, gauge, refined, feedback, point, replica):
    center = tuple(interval.mid() for interval in box)
    jacobian = gauge.enclosure(tables, None, *box, 64)
    preconditioner = refined["preconditioner"](jacobian)
    assert preconditioner is not None
    endpoint = gauge.taylor(tables, None, *center)
    residual = [replica["dot"](row, endpoint) for row in gauge.rows]
    pure_image, _ = refined["newton"](box, center, residual, jacobian, preconditioner)
    rows = replica["weighted_rows"](preconditioner, gauge.rows)
    _, projected, _ = feedback["normalized_feedback"](
        gauge, point, tables, None, box, rows, strength
    )
    return tuple(value - strength * delta for value, delta in zip(pure_image, projected, strict=True))


def evaluate(number, w_limits, length_limits, reference, model, gauge, refined, feedback,
             point, replica, heights):
    height, record = heights["certify_height"](number, model["theta"])
    assert tuple(record["counts"]) == (number - 1, number)
    target = doubled_spectra(model, gauge, height)
    tables = [ref + 12 * row for ref, row in zip(reference, target, strict=True)]
    assert len(tables) == 5 and all(len(row) == 117 for row in tables)
    initial = tuple(arb(lo).union(arb(hi)) for lo, hi in (w_limits, length_limits))
    image = fixed_point_image(tables, initial, arb(0).union(1), gauge, refined, feedback,
                              point, replica)
    assert all(b.contains_interior(v) for b, v in zip(initial, image, strict=True))
    encode = replica["bounds"]
    box = initial
    for _ in range(3):
        image_at_one = fixed_point_image(tables, box, arb(1), gauge, refined, feedback,
                                         point, replica)
        box = tuple(b.intersection(v) for b, v in zip(box, image_at_one, strict=True))

    pure = gauge.taylor(tables, None, *box)
    difference, _, _ = feedback["normalized_feedback"](gauge, point, tables, None, box, [], arb(1))
    first, second, third = [a + z for a, z in zip(pure, difference, strict=True)]
    common = first.intersection(second).intersection(third)
    energy = 1000 * box[1].exp() / 10**15
    assert common > 0 and energy > 1 and energy < 10
    return {
        "index": number, "height_counts": list(record["counts"]),
        "parameter_box": [w_limits, length_limits], "all_strength_image_e12": encode(image),
        "full_feedback_parameters_e12": encode(box), "energy_in_1e15_GeV_e12": encode([energy])[0],
        "inverse_alpha_e12": encode([common])[0],
        "g_e12": encode([(4 * arb.pi() / common).sqrt()])[0],
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    ctx.prec, ctx.threads = 160, 1
    replica = checked("one-doubled-replica-full-feedback")
    heights = checked("four-high-magnetic-targets")
    free = checked("free-reference-chiral-gauge")
    refined = checked("refined-340-gauge")
    feedback = checked("light-yukawa-full-magnetic-rectangles")
    point = checked("light-yukawa-magnetic-targets")
    gauge = replica["fixed_table_flow"](refined, free)
    feedback["check_inputs"](gauge, point, checked("flavour-symmetry-gap")["ckm"])
    model = free["same"]["load_model"]()
    reference_zero = acb.zeta_zero(35)
    assert reference_zero.real == arb(1) / 2
    reference = doubled_spectra(model, gauge, reference_zero.imag)
    rows = [evaluate(*entry, reference, model, gauge, refined, feedback, point, replica,
                     heights) for entry in BOXES]
    bands = [row["energy_in_1e15_GeV_e12"] for row in rows]
    assert all(lower[1] < upper[0] for lower, upper in zip(bands, bands[1:]))
    print(json.dumps(rows, ensure_ascii=False, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
