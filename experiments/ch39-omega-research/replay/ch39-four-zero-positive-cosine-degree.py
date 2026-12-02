"""Certify the minimum positive cosine degree for four actual clock readings."""

import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_series, ctx

ROOT = Path(__file__).resolve().parent
DEGREE = 5_216_790
ORDINALS = {991831665: "gauge", 1939980794: "gauge",
            1665780304: "top", 2852211511: "top"}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def clock_boxes():
    source = ROOT / "ch39-difference-clock-event-fft-certify.stdout.json"
    records = json.loads(source.read_text())["certificate"]
    boxes = []
    for record in records:
        n = record["ordinal_n"]
        require(ORDINALS.get(n) == record["family"], f"unexpected sample {n}")
        require(record["endpoint_counts"] == [n - 1, n], f"ordinal {n}")
        left, right = record["d_scaled_1e18"]
        require(right == left + 1 and left * right > 0, f"clock box {n}")
        box = abs((arb(left) / 10**18).union(arb(right) / 10**18))
        boxes.append((n, box))
    require(len(boxes) == 4 and {n for n, _ in boxes} == ORDINALS.keys(),
            "expected four distinct samples")
    boxes.sort(key=lambda entry: entry[1].mid())
    require(all(a < b for (_, a), (_, b) in zip(boxes, boxes[1:])),
            "clock magnitudes are not strictly ordered")
    return boxes


def up_probability(c, polynomials, evaluate):
    """Largest-eigenvalue projector entry and its derivative in c."""
    x = arb_series([c, 1], prec=2)
    e1, e2, e3, h, _, square, _ = [evaluate(poly, x) for poly in polynomials]

    def cubic(t):
        return ((t - e1[0]) * t + e2[0]) * t - e3[0]

    def slope(t):
        return (3 * t - 2 * e1[0]) * t + e2[0]

    left, right = arb(7) / 8, arb(9) / 8
    eigen = left.union(right)
    # The other eigenvalues are nonnegative and their sum is less than left.
    require(cubic(left) < 0 < cubic(right) and e1[0] < 2 * left,
            f"largest eigenvalue bracket at {c}")
    require(slope(eigen) > 0, f"simple eigenvalue at {c}")
    for _ in range(6):
        mid = eigen.mid()
        eigen = eigen.intersection(mid - cubic(mid) / slope(eigen))

    derivative = (e1[1] * eigen**2 - e2[1] * eigen + e3[1]) / slope(eigen)
    t = arb_series([eigen, derivative], prec=2)
    return (square + (t - e1) * h + e3 / t) / ((3 * t - 2 * e1) * t + e2)


def level_box(up, target):
    left, right = arb(-1), arb(1)
    require(up(left)[0] > target > up(right)[0], "unbracketed level")
    for _ in range(110):
        middle = (left + right) / 2
        value = up(middle)[0]
        if value > target:
            left = middle
        else:
            require(value < target, "unresolved bisection sign")
            right = middle
    return left.union(right)


def loss(k, r):
    return 2 * (arb.pi() * k * r).sin()**2


def main():
    ctx.prec, ctx.cap = 384, 3
    cp = run_path(str(ROOT / "ch39-cp-ensemble-test.py"))
    # Some source modules set the process-wide precision while loading.
    ctx.prec, ctx.cap = 384, 3
    two, flavor = cp["two"], cp["flavor"]
    boxes = clock_boxes()
    reference_phase, reference = flavor["singlet"](11661)
    amplitude = flavor["singlet_at"]({724: acb(1), 804: acb(1)})[1]
    matrix = flavor["reference_matrix"]()
    spectral = two["spectral_data"]()

    def up(c):
        return up_probability(c, spectral, two["evaluate"])

    # Each interval proves a strict derivative bound for all its points.
    derivative_max = max(up((arb(i) / 256).union(arb(i + 1) / 256))[1].upper()
                         for i in range(-256, 256))
    require(derivative_max < arb("-9.12e-4"), "strict upper bound for U derivative")
    print("U'(c) upper bound on [-1,1]", derivative_max.str(14))

    u_ref = up(reference)[0]
    direct_ref, _, j_ref = cp["matrix_readings"](matrix, reference_phase)
    require(u_ref > 0 and u_ref.overlaps(direct_ref[6]) and j_ref > 0,
            "reference matrix or sign of J")
    tolerance = arb(1) / 1000
    c_low = level_box(up, (1 + tolerance) * u_ref)
    c_high = level_box(up, (1 - tolerance) * u_ref)
    require(-1 < -amplitude < c_low < reference < c_high < amplitude < 1,
            "allowed interval inside the amplitude range")
    lower, upper = 1 - c_high / amplitude, 1 - c_low / amplitude
    require(0 < lower < upper, "positive loss interval")

    r_min, r_max = boxes[0][1], boxes[-1][1]
    require(0 < r_min < r_max and 2 * DEGREE * r_max < 1,
            "all positive harmonics stay on the increasing half-lobe")
    cutoff = upper / lower
    excluded = DEGREE - 1
    lower_margin = loss(excluded, r_max) / loss(excluded, r_min) - cutoff
    upper_margin = cutoff - loss(DEGREE, r_max) / loss(DEGREE, r_min)
    require(lower_margin > arb("9.22e-9"), "strict degree exclusion")
    require(upper_margin > arb("5.38e-9"), "strict ratio feasibility")
    weight = arb(560528725) / 10**11
    require(0 < lower / loss(DEGREE, r_min) < weight
            < upper / loss(DEGREE, r_max) < 1, "fixed rational weight")
    print("A, c_ref, U_ref, J_ref",
          *(value.str(20) for value in (amplitude, reference, u_ref, j_ref)))
    print("L, H, H/L", *(value.str(20) for value in (lower, upper, cutoff)))
    print(f"R({excluded}) - H/L", lower_margin.str(14))
    print(f"H/L - R({DEGREE})", upper_margin.str(14))

    for ordinal, r in boxes:
        c = amplitude * (1 - weight * loss(DEGREE, r))
        phase = two["invariant"]["phase"](c)
        probabilities, _, signed_j = cp["matrix_readings"](matrix, phase)
        u_error, j_error = probabilities[6] / direct_ref[6] - 1, signed_j / j_ref - 1
        require(signed_j > 0 and up(c)[0].overlaps(probabilities[6]),
                f"direct matrix at ordinal {ordinal}")
        require(abs(u_error) < arb("0.000999999")
                and abs(j_error) < arb("0.000611"), f"tolerance at ordinal {ordinal}")
        print(ordinal, "U/U_ref - 1", u_error.str(15), "J/J_ref - 1", j_error.str(15))

    print("Minimum positive cosine degree:", DEGREE)


if __name__ == "__main__":
    main()
