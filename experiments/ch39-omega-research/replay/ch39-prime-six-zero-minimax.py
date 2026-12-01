"""Certify all six jumps and both continuous/count and discrete/height minimax fits."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from types import ModuleType

from flint import __FLINT_VERSION__, __version__, acb, arb, ctx, fmpq


BASE = 58850
COUNT = 76288
SCALE = 10**14
# Nominated brackets, not presumed zero locations. All must pass sign tests.
LOWER_CODES = (
    47969801169116,
    142641030743808,
    168439274922311,
    265445388209545,
    323169469232742,
    368133189937201,
)
BASELINE_SHA = "e9a7273a056fd864a6cd118676dd60995fc5dd23e0b88df70ee37619bfd40b50"


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def baseline_module():
    path = Path(__file__).with_name("ch39-prime-only-window-endpoints.py")
    source = path.read_bytes()
    require(sha256(source).hexdigest() == BASELINE_SHA, "baseline code differs from 81a588da")
    module = ModuleType("prime_endpoint_baseline")
    exec(compile(source, str(path), "exec"), module.__dict__)
    return module


def theta(t):
    return acb(arb(1) / 4, t / 2).lgamma().imag - t * arb.pi().log() / 2


def hardy_z(model, t):
    """Direct finite-prime EM sum at sigma=1/2; no zeta/zero/count API."""
    cutoff, order = model.cutoff, model.order
    phases = model.phases(t)
    s = acb(arb(1) / 2, t)
    total = acb(1)
    for n in range(2, cutoff):
        total += phases[n] * (-model.logs[n] / 2).exp()
    correction = cutoff / (s - 1) + arb(1) / 2
    product = s / cutoff
    for k, coefficient in enumerate(model.bernoulli, 1):
        correction += coefficient * product
        if k < order:
            product *= (s + 2 * k - 1) / cutoff
            product *= (s + 2 * k) / cutoff
    total += phases[cutoff] * (-model.logs[cutoff] / 2).exp() * correction
    ratio = (t**2 + (2 * order + 1)**2).sqrt() / (2 * arb.pi() * cutoff)
    remainder = 4 * arb(cutoff).sqrt() * ratio**(2 * order) / (2 * order - arb(1) / 2)
    rotation = acb(0, theta(t)).exp()
    # |e^{i theta}|=1, so the real part inherits the complex EM error bound.
    z = (rotation * total).real + arb(0, remainder.upper())
    return z, remainder


def outward(value, digits=12):
    """Exact rational outward rounding, with decimal strings for portable evidence."""
    factor = 10**digits
    lo, hi = value.lower().fmpq(), value.upper().fmpq()
    low = Fraction(int(lo.p), int(lo.q)) * factor
    high = Fraction(int(hi.p), int(hi.q)) * factor

    def decimal(code):
        sign = "-" if code < 0 else ""
        integer, fractional = divmod(abs(code), factor)
        return f"{sign}{integer}.{fractional:0{digits}d}"

    return [decimal(low.__floor__()), decimal(high.__ceil__())]


def bracket(lo, hi):
    return arb(lo).union(arb(hi))


def verify_guards(model, baseline, depth):
    # Recompute the four search guards and the two pairs bracketing window II.
    labels = {"58850-2^-20", "58850+2^-20", "58854-2^-20", "58854+2^-20",
              "e3-", "e3+", "e4-", "e4+"}
    expected = [COUNT, COUNT, COUNT + 2, COUNT + 2, COUNT + 3, COUNT + 3,
                COUNT + 6, COUNT + 6]
    rows = [baseline.endpoint_count(model, label, arb(n) / d, depth)
            for label, n, d in baseline.HEIGHTS if label in labels]
    require([row["N"] for row in rows] == expected, "guard/window counts failed")
    return rows


def verify_zeros(model):
    rows, roots = [], []
    for j, code in enumerate(LOWER_CODES, 1):
        lo = fmpq(code, SCALE)
        hi = fmpq(code + 1, SCALE)
        require(0 < lo < hi < 4 and (j == 1 or LOWER_CODES[j-2] + 1 < code),
                "invalid separation of brackets")
        left, lerr = hardy_z(model, BASE + arb(lo))
        right, rerr = hardy_z(model, BASE + arb(hi))
        require((left < 0 and right > 0) or (left > 0 and right < 0),
                f"Hardy Z sign certificate failed for bracket {j}: {left}, {right}")
        rows.append({"index": COUNT + j, "offset_codes": [code, code + 1],
                     "signs": [1 if left > 0 else -1, 1 if right > 0 else -1],
                     "Z_left": outward(left, 19), "Z_right": outward(right, 19),
                     "EM_error_upper": outward(max(lerr.upper(), rerr.upper()), 22)[1]})
        roots.append(bracket(lo, hi))
    # With a total multiplicity of six between the verified guards, the six
    # disjoint sign-change brackets each contain exactly one simple line zero.
    return rows, roots


def certify_slacks(points, slope, intercept, error, active):
    rows = []
    for label, x, y in points:
        residual = intercept + slope * x - y
        if label in active:
            # These equalities hold algebraically by the three-point formula.
            sign = active[label]
            require((residual - sign * error).contains(0), f"active formula mismatch: {label}")
            require(sign * residual > 0, f"active sign mismatch: {label}")
            slack = None
        else:
            slack = error - abs(residual)
            require(slack > 0, f"inactive constraint not strict: {label}")
        rows.append({"point": label, "residual": outward(residual),
                     "slack": None if slack is None else outward(slack)})
    return rows


def minimax(roots, baseline):
    # Shift heights and counts before arithmetic. Active triplet 2-,3+,4-.
    x2, x3, x4 = roots[1:4]
    weight = (x3 - x2) / (x4 - x2)
    count_slope = 2 / (x4 - x2)
    count_error = 1 - weight
    count_intercept = 1 + count_error - count_slope * x2
    require(0 < weight < 1 and count_slope > 0 and count_error > arb(1) / 2,
            "count alternation assumptions failed")
    points = [("left endpoint", arb(0), 0), ("right endpoint", arb(4), 6)]
    for j, root in enumerate(roots, 1):
        points.extend([(f"{j}-", root, j-1), (f"{j}+", root, j)])
    count_rows = certify_slacks(points, count_slope, count_intercept, count_error,
                               {"2-": 1, "3+": -1, "4-": 1})

    # At j=2,3,4 the height residuals alternate as (-,+,-).
    height_slope = (x4 - x2) / 2
    height_error = (x2 + x4 - 2*x3) / 4
    height_intercept = x2 - height_error - 2*height_slope
    require(height_slope > 0 and height_error > 0, "height alternation assumptions failed")
    height_rows = certify_slacks([(str(j), arb(j), x) for j, x in enumerate(roots, 1)],
                                height_slope, height_intercept, height_error,
                                {"2": -1, "3": 1, "4": -1})

    window = {label: arb(n) / d - BASE for label, n, d in baseline.HEIGHTS if label.startswith(("e3", "e4"))}
    integer_inverse = (3 - count_intercept) / count_slope
    midpoint_inverse = (arb(5)/2 - count_intercept) / count_slope
    height_prediction = height_intercept + 3*height_slope
    require((midpoint_inverse - height_prediction).contains(0), "midpoint formula mismatch")
    require(window["e3+"] < x3 < window["e4-"], "true zero not strictly inside window II")
    for pred in (integer_inverse, midpoint_inverse, height_prediction):
        require(pred > window["e4+"], "prediction not certified above window II")
    # An offset delta in the readout level 3+delta is a separate convention.
    e3 = bracket(window["e3-"], window["e3+"])
    e4 = bracket(window["e4-"], window["e4+"])
    delta_left = count_intercept + count_slope * e3 - 3
    delta_right = count_intercept + count_slope * e4 - 3
    require(delta_left < -1 < delta_right < -arb(1)/2, "offset margin failed")
    return {
        "count": {"error": outward(count_error), "slope": outward(count_slope),
                  "intercept_relative": outward(count_intercept), "weight_at_4": outward(weight),
                  "active": ["2-", "3+", "4-"], "all_constraints": count_rows},
        "height": {"error": outward(height_error), "slope": outward(height_slope),
                   "intercept_relative": outward(height_intercept), "active": [2, 3, 4],
                   "all_constraints": height_rows},
        "window_II": {"left": outward(BASE + e3), "right": outward(BASE + e4),
                      "actual_76291": outward(BASE + x3),
                      "count_integer_inverse": outward(BASE + integer_inverse),
                      "count_midpoint_inverse": outward(BASE + midpoint_inverse),
                      "height_prediction": outward(BASE + height_prediction),
                      "integer_inverse_above_outer_right_by": outward(integer_inverse-window["e4+"]),
                      "height_prediction_above_outer_right_by": outward(height_prediction-window["e4+"]),
                      "offset_left_for_window": outward(delta_left),
                      "offset_right_for_window": outward(delta_right)},
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--recheck", action="store_true")
    args = parser.parse_args()
    cutoff, order, degree, bits, depth = (32768, 24, 56, 192, 6) if args.recheck else (16384, 40, 52, 128, 4)
    ctx.prec, ctx.threads = bits, 1
    baseline = baseline_module()
    model = baseline.EulerMaclaurin(cutoff, order, degree)
    guards = verify_guards(model, baseline, depth)
    rows, roots = verify_zeros(model)
    fit = minimax(roots, baseline)
    # The core certificate hash omits precision-dependent ball displays.
    core = {"base": BASE, "count_base": COUNT, "scale": SCALE, "codes": LOWER_CODES,
            "guard_counts": [row["N"] for row in guards],
            "signs": [row["signs"] for row in rows],
            "count_active": fit["count"]["active"], "height_active": fit["height"]["active"],
            "window_II": "actual inside; integer inverse, midpoint inverse and height fit above",
            "fit": fit}
    print(json.dumps({"baseline_sha256": BASELINE_SHA, "python_flint": __version__, "flint": __FLINT_VERSION__,
                      "cutoff": cutoff, "prime_count": len(model.primes), "order_2K": 2*order,
                      "degree": degree, "bits": bits, "guards": guards, "bracket_scale": SCALE,
                      "zeros": rows, "fit": fit, "core": core,
                      "core_sha256": sha256(json.dumps(core, sort_keys=True, separators=(",", ":")).encode()).hexdigest()},
                     indent=2))


if __name__ == "__main__":
    main()
