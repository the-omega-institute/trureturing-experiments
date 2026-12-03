"""Verify the Poisson logdet gradients on the native 19-point shell."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, ctx

ACTIVE = ((1, 0), (0, 1), (1, -1))
COUNTS = {(0, 0): (433, 21), (1, 0): (42, 3), (0, 1): (42, 3), (1, -1): (12, 0)}
DEFICIT_CAP = "0.00000000448"


def load_inputs(replay):
    ctx.prec = 224
    winding = run_path(str(replay / "ch39-mincut-global-winding.py"))
    shell = run_path(str(replay / "ch39-three-ray-chiral-boundary.py"))
    reference = run_path(str(replay / "ch39-mincut-reference-ckm-action.py"))
    flavor = run_path(str(replay / "ch39-chiral-neutral-flavor-phase.py"))
    integer_shell = run_path(str(replay / "ch39-mincut-real-triangle-tomography.py"))
    ctx.prec = 224

    x = -arb(523) / 50000
    eta = reference["reference_angles"](flavor)[0]
    assert arb("-.149655763810769") < eta < arb("-.149655763810768"), "reference branch"
    y = x - eta

    pole = shell["soft"]["pole"]
    tuned = set(shell["soft"]["star"]["orbit"])
    edges = shell["geo"]["edges"]
    assert len(shell["geo"]["sites"]) == 19 and len(edges) == 135, "shell graph size"
    assert len(tuned) == 3 and pole not in tuned, "three softened spokes"
    assert all(length not in (200, 724, 804) for i, j, length, _ in edges if pole in (i, j)), (
        "pole edges have neither the chord-200 sign nor a clock"
    )
    source = winding["terms"](shell)
    assert {m: (len(rows), sum(soft for _, soft in rows)) for m, rows in source.items()} == COUNTS

    # Both enumerators visit the same increasing vertex triples. Retain all
    # 529 records to compare the unit, orientation and soft bit face by face.
    exact = defaultdict(list)
    for face, (frequency, pair) in integer_shell["enumerate_faces"]().items():
        soft = int(pole in face and bool(tuned.intersection(face)))
        exact[frequency].append((face, pair, soft))
    assert set(exact) == set(source)
    groups = {}
    for frequency, records in exact.items():
        units = {pair: integer_shell["unit"](pair) for _, pair, _ in records}
        for (face, pair, soft), (phase, source_soft) in zip(records, source[frequency], strict=True):
            assert soft == source_soft and (units[pair] - phase).contains(0), (
                "triangle disagrees with original oriented action", face, frequency
            )
        if frequency in ACTIVE:
            i, j = frequency
            rotation = acb(0, i * x + j * y).exp()
            counts = Counter((pair, soft) for _, pair, soft in records)
            groups[frequency] = [
                (rotation * units[pair], soft, count)
                for (pair, soft), count in counts.items()
            ]

    assert acb.zeta_zero(1).imag > 14
    assert shell["soft"]["point"]["study"]["offset"] > 0
    assert arb(23) / 25 * arb(2)**-20 / 14**2 < arb(DEFICIT_CAP)
    print("Triangles: 529, active: 96, soft: 27, active soft: 6")
    print("Frequency counts (total, soft):", COUNTS)
    print("Target (x, y):", x.str(17), y.str(17))
    return groups, source, winding, x, y


def certify_face_bounds(groups):
    assert all(
        2 * (1 - phase.real) > arb(".00000167")
        for rows in groups.values()
        for phase, _, _ in rows
    ), "every active face stays away from 1 at the target"

    for frequency, lower, upper in (
        ((1, 0), ".04719", ".04720"),
        ((0, 1), ".08891", ".08892"),
    ):
        soft_rows = [(phase, count) for phase, soft, count in groups[frequency] if soft]
        assert sum(count for _, count in soft_rows) == 3
        assert all(phase.real > arb(".99") and arb(lower) < phase.imag < arb(upper)
                   for phase, _ in soft_rows)
    assert 3 / arb(".04719") + 3 / arb(".08891") < 100
    print("Active 2(1-Re u) > 0.00000167")
    print("Soft x/r > 0.14157, soft y/r > 0.26673, soft (x+y)/r < 100")


def check_gradient_sign(replay, groups, source, winding, x, y):
    original = run_path(str(replay / "ch39-height-independent-flavor-vacuum.py"))
    radius, order = arb(1) / 2, 160
    partial = [arb(0) for _ in range(4)]
    for k in range(1, order + 1):
        columns = original["gradient_columns"](winding, source, k, x, y)
        partial = [value + radius**k * column / k
                   for value, column in zip(partial, columns, strict=True)]

    closed = [arb(0) for _ in range(4)]
    for (i, j), group in groups.items():
        for phase, soft, count in group:
            kernel = count * radius * phase.imag / ((radius - phase.real)**2 + phase.imag**2)
            for index, direction in enumerate((i, j, soft * i, soft * j)):
                closed[index] += direction * kernel
    tail = 96 * radius**order
    assert all(abs(a - b) < tail for a, b in zip(partial, closed, strict=True)), "gradient sign"
    print("Four original gradient columns at r=1/2 agree within 96 * 2^-160")


def certify_bare_projection(groups):
    # (1,1) annihilates the (1,-1) frequency. Work with the
    # derivative divided by r, including its continuous value at r=0.
    rows = [(phase.real, phase.imag**2, count * phase.imag)
            for frequency in ACTIVE[:2]
            for phase, _, count in groups[frequency]]
    floor = arb(7) / 2
    pending = [(0, 1)]
    leaves = 0
    max_denominator = 1
    while pending:
        left, denominator = pending.pop()
        radius = (arb(left) / denominator).union(arb(left + 1) / denominator)
        divisors = [(radius - cosine)**2 + sine_squared for cosine, sine_squared, _ in rows]
        if all(divisor > 0 for divisor in divisors):
            projected = sum(numerator / divisor
                            for (_, _, numerator), divisor in zip(rows, divisors, strict=True))
            if projected > floor:
                leaves += 1
                max_denominator = max(max_denominator, denominator)
                continue
        assert denominator < 2**22, ("unresolved attenuation interval", left, denominator)
        pending.extend(((2 * left, 2 * denominator), (2 * left + 1, 2 * denominator)))

    assert floor - 100 * arb(DEFICIT_CAP) > arb("3.49")
    print("Closed dyadic cover of [0, 1]:", leaves, "cells, max denominator", max_denominator)
    print("Bare (1,1) projection/r > 7/2, softened (1,1) projection/r > 3.49")


def main():
    if len(sys.argv) > 2:
        raise SystemExit("Usage: python3 -B ch39-poisson-logdet-stationarity.py [REPLAY_DIR]")
    if not __debug__:
        raise SystemExit("Run without -O to enable the interval checks")
    replay = Path(sys.argv[1]).resolve() if len(sys.argv) == 2 else Path(__file__).resolve().parent
    groups, source, winding, x, y = load_inputs(replay)
    certify_face_bounds(groups)
    check_gradient_sign(replay, groups, source, winding, x, y)
    certify_bare_projection(groups)


if __name__ == "__main__":
    main()
