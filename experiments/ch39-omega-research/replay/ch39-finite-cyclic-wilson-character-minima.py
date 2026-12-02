#!/usr/bin/env python3
"""Replay the exact Wilson-minimum bounds and the extended closed gauge band."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
CURVATURE = "ch39-two-fixed-mass-cross-background-angle-cost.py"
CURVATURE_HASH = "d7fc8ca7d4a6c8dfd6f9ca82c3c524832945ad916a36bebc36e8eccebb9fc8ed"
BAND = "ch39-two-fixed-mass-restoring-band-all-scale.py"
BAND_HASH = "01a8c59465a1f62edcebd2b2d60af88aed35a6b63481316e7417ae70db591110"

LAMBDA = F(1, 20_000_000)
GLOBAL_QUADRATIC = F("0.0081858")
CURVATURE_LO, CURVATURE_HI = F("4.2566196"), F("33.888472")
COARSE_RADIUS, LOCAL_RADIUS = F("4e-5"), F("93.49e-9")
LEFT, JOIN, RIGHT = F("8.0283e-9"), F("9.27e-9"), F("73.82e-9")
RIGHT_MINIMUM = F("73.805e-9")
EXTENSION_FLOOR = F(".0035")


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def load(name, digest):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"fixed source: {name}")
    return run_path(str(path))


def certify_angle_bounds():
    source = load(CURVATURE, CURVATURE_HASH)
    source["main"]()
    require(source["OUTER"] == LOCAL_RADIUS, "local curvature radius")
    pi_lo, pi_hi = source["pi_bounds"]()
    sqrt3_lo = F("1.7320508075688772935")
    require(0 < sqrt3_lo and sqrt3_lo**2 < 3, "directed square root")
    amplitude = 2 * pi_hi * LAMBDA
    require(GLOBAL_QUADRATIC > 2 * pi_hi**2 * LAMBDA, "K <= 2 positivity")
    require(amplitude < GLOBAL_QUADRATIC * COARSE_RADIUS, "coarse localization")

    # At the larger radius the near term grows quadratically. The far term
    # stays fixed, so scaling their sum gives a conservative estimate.
    wide_variation = F("2.46e-8") * (COARSE_RADIUS / LOCAL_RADIUS)**2
    require(wide_variation < F(".00451") and CURVATURE_LO - wide_variation > 4,
            "curvature on the coarse localization interval")
    require(amplitude < 4 * LOCAL_RADIUS, "localization to the fine curvature interval")

    # The active branch satisfies sin(phi + 2*pi*t) <= -sqrt(3)/2 + 2*pi*t.
    restoring_bound = CURVATURE_HI + 4 * pi_hi**2 * LAMBDA
    require(restoring_bound * LEFT < pi_lo * LAMBDA * sqrt3_lo,
            "strict lower endpoint for every active branch")
    require(amplitude < CURVATURE_LO * RIGHT_MINIMUM,
            "strict upper endpoint for every active branch")
    require(LEFT < JOIN < RIGHT_MINIMUM < RIGHT < LOCAL_RADIUS,
            "join and certified angle coverage")
    print("K=1,2: unique zero angle. K>=3: every minimum has 8.0283 < 1e9*abs(d) < 73.805.",
          flush=True)


def certify_extension():
    band = load(BAND, BAND_HASH)
    require((band["LEFT"], band["RIGHT"]) == (JOIN, RIGHT), "old closed endpoints")
    require(2 * (RIGHT - LEFT) == F("1.315834e-7"), "signed closed-band Haar measure")
    ctx.prec, ctx.threads = 160, 1
    flow = band["make_flow"]()
    ball = band["ball"]
    require(23 < (arb(10**13) / flow.mu0).log(), "lower physical endpoint covered")

    cells = []

    def visit(lo, hi, depth):
        result, failure = band["certify"](flow, lo, hi)
        if result is None or not result[1] > ball(EXTENSION_FLOOR):
            require(depth < band["MAX_DEPTH"],
                    f"unresolved angle [{lo}, {hi}]: {failure or result[1]}")
            mid = (lo + hi) / 2
            visit(lo, mid, depth + 1)
            visit(mid, hi, depth + 1)
            return
        cut, margin, gauge = result
        cells.append((lo, hi, margin, gauge))
        print(f"extension [{lo}, {hi}] cut={cut.str(18)} "
              f"spread>{margin.str(12)} gauge>{gauge.str(12)}", flush=True)

    visit(LEFT, JOIN, 0)
    require(cells[0][0] == LEFT and cells[-1][1] == JOIN and
            all(a[1] == b[0] for a, b in zip(cells[:-1], cells[1:], strict=True)),
            "gapless closed extension")
    margin = min(cell[2] for cell in cells)
    gauge = min(cell[3] for cell in cells)
    require(margin > ball(".0047") > ball(EXTENSION_FLOOR) and gauge > ball("11.09"),
            "strict extension floors")
    print(f"extension boxes={len(cells)} spread>{margin.str(17)} gauge>{gauge.str(17)}",
          flush=True)


if __name__ == "__main__":
    certify_angle_bounds()
    certify_extension()
