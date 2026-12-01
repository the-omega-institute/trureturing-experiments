"""Replay a two-angle witness for positive Haar-averaged disagreement."""

from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


REPLAY = Path(__file__).resolve().parent
INDEX = 8359
ARCS = (244, 724, 804)
RADIUS = "0.0001"


def clock_velocity():
    square_classes = (2 * 13 * 31 * 61, 2 * 7 * 181, 2 * 3 * 37 * 67)
    square_factors = (4, 28, 12)
    primes = (2, 3, 7, 13, 31, 37, 61, 67, 181)
    assert all(all(p % k for k in range(2, p)) for p in primes)
    for arc, core, factor in zip(ARCS, square_classes, square_factors):
        assert arc * (3468 - arc) == factor**2 * core
        assert 2 * (1734 - arc) % 1734 != 0
    angles = [(1 - arb(arc) / 1734).acos() for arc in ARCS]
    return tuple(angle - angles[0] for angle in angles[1:])


def center_at(height, velocity):
    period = 2 * arb.pi()
    center = []
    for speed in velocity:
        angle = height * speed
        winding = ((angle + arb.pi()) / period).floor().unique_fmpz()
        assert winding is not None
        center.append(angle - winding * period)
    return tuple(center)


def gauge_box(square, model, reference, center, radius, has_root):
    phases = {arc: acb(0, angle).exp() for arc, angle in zip(ARCS[1:], center)}
    tables = square["tables_for"](model, reference, phases, radius)
    root = square["root_region"](tables) if has_root else None
    excluded, contained = square["decade"]["classify"](tables, root)
    assert bool(contained) == has_root
    print("gauge search boxes", excluded, contained, flush=True)
    if has_root:
        w, log_scale = root
        scale = 1000 * log_scale.exp()
        assert arb("-.45") < w < arb("-.40") and arb("1e15") < scale < arb("1e16")
        print("actual root w and GeV", w.str(12), scale.str(12), flush=True)


def verify():
    hardy = run_path(str(REPLAY / "ch39-prime-hardy-gram-gauge.py"))
    control = run_path(str(REPLAY / "ch39-smooth-count-gauge-control.py"))
    joint = run_path(str(REPLAY / "ch39-joint-gauge-yukawa-rh-density.py"))
    square = joint["square"]
    ctx.prec = 384

    actual = hardy["bracket"](INDEX)
    smooth = control["smooth"](INDEX)
    assert arb.gram_point(INDEX - 2) < smooth < arb.gram_point(INDEX - 1)
    model, reference = square["geometry"](hardy["bracket"](35))
    velocity = clock_velocity()
    radius = arb(RADIUS)
    positive = center_at(actual, velocity)
    negative = center_at(smooth, velocity)
    shift = actual - smooth
    assert arb("-.189946350656") < shift < arb("-.189946350655")
    assert all((a - b - shift * speed).contains(0)
               for a, b, speed in zip(positive, negative, velocity))
    for label, center in (("actual", positive), ("smooth", negative)):
        print(label, "center in radians", *(angle.str(15) for angle in center), flush=True)

    gauge_box(square, model, reference, negative, radius, False)
    gauge_box(square, model, reference, positive, radius, True)
    # The matter solver compares equivalent point matrices before moving the
    # spectrum across the box. Include the certified center error in its radius.
    matter_center = tuple(angle.mid() for angle in positive)
    center_error = arb("1e-20")
    assert all(abs(angle - mid) < center_error for angle, mid in zip(positive, matter_center))
    gap, strength = joint["matter_box"](matter_center, (radius + center_error).upper())
    assert gap > 0 and strength > arb(".49196")
    print("actual Higgs gap and J lower bound", gap.str(12), strength.str(12), flush=True)

    # Equal measures of the two one-sided differences double the witness area.
    disagreement_lower = 2 * (radius / arb.pi())**2
    perimeter_lower = disagreement_lower / abs(shift)
    assert disagreement_lower > arb("2.0264e-9")
    assert perimeter_lower > arb("1.0668e-8")
    print("both events d(shift) >=", disagreement_lower.str(15), flush=True)
    print("both events directional perimeter >=", perimeter_lower.str(15), flush=True)


if __name__ == "__main__":
    verify()
