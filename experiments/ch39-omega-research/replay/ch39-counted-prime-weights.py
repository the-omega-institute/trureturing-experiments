"""Certify fixed-background angular minima for counted, positive prime weights."""
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

CLOCK = run_path(str(Path(__file__).with_name("ch39-common-clock-height-two-billion.py")))
PRIMES = tuple(p for p in range(2, 68) if all(p % q for q in range(2, isqrt(p) + 1)))
ORDINAL = 4_931_142_254
WINDING = 14_916_169


def certify():
    ctx.prec, ctx.threads = 224, 1
    require = CLOCK["require"]
    pi = arb.pi()
    lam = arb(1) / 20_000_000
    low = arb("18.2125926048") - arb("0.0000010246")
    high = arb("18.2125926051") + arb("0.0000010246")
    gamma = acb.zeta_zero(ORDINAL).imag
    phases = {p: acb(0, gamma * arb(p).log()).exp() for p in PRIMES}
    omega = acb(-arb(1) / 2, arb(3).sqrt() / 2)
    rotations = (1, omega, omega.conjugate())
    multiplicities = (7, 6, 6)

    def moments(z, temperature, d):
        h = pi * d
        arm = acb(2 * h.sin()**2, -(2*h).sin()) * z / (temperature * lam)
        direction = acb(0, -1) * acb(0, 2*h).exp() * z
        weights = [m * (-(o * arm).real).exp() for m, o in zip(multiplicities, rotations)]
        projections = [-(o * direction).real for o in rotations]
        return weights, projections

    def slope(z, temperature, d, curvature):
        weights, projections = moments(z, temperature, d)
        mean = sum(w*v for w, v in zip(weights, projections)) / sum(weights)
        return (curvature * d / (2*pi*lam) - mean) / (pi*d).cos()

    def tail_box(exponent):
        # Each smaller phase differs from the 67 phase in modulus by at most two.
        radius = 2 * sum((arb(p)/67)**exponent for p in PRIMES[:-1])
        delta = (-radius).union(radius)
        return phases[67] + acb(delta, delta)

    def endpoints(z, temperature, a, b):
        return slope(z, temperature, a, high), slope(z, temperature, b, low)

    inner = arb("93.49e-9")
    outer = arb("0.00004")
    require(low * inner / 2 > 2*pi*lam and arb("0.0081858")*outer > 2*pi*lam,
            "failed outer comparison")
    v, ratio = CLOCK["clocks"]()
    wall = CLOCK["integer"]((ratio*WINDING + arb(1)/2).floor())
    report = {}
    for window, denominator, first in ((2, 15, 171), (3, 21, 190)):
        temperature = arb(29)/denominator
        a, b = (arb(k)/CLOCK["D"] for k in CLOCK["WINDOWS"][window])
        d = a.union(b)
        detuning = (WINDING-d)/gamma-v
        wall_distance = abs(ratio*(WINDING-d)-wall)
        require(abs(detuning) < arb(2)**-48 and wall_distance < arb(1)/1024,
                "clock window failed")

        boxes = []
        for exponent in range(first, 256):
            counts = [p**exponent for p in PRIMES]
            boxes.append(sum(w*phases[p] for p, w in zip(PRIMES, counts)) / sum(counts))
        boxes.append(tail_box(256))
        bounds = [endpoints(z, temperature, a, b) for z in boxes]
        left = max(x.upper() for x, y in bounds)
        right = min(y.lower() for x, y in bounds)
        require(left < 0 and right > 0, f"endpoint signs unresolved in window {window}")

        # Every actual z in tail_box(first) is a convex combination of unit phases.
        # Hence the expectation of the second phase derivative contributes at most 4 pi² lambda.
        z = tail_box(first)
        edges = [inner * (i-512)/512 for i in range(1025)]
        curvature_bounds = []
        for lower_edge, upper_edge in zip(edges, edges[1:]):
            weights, vals = moments(z, temperature, lower_edge.union(upper_edge))
            center = (sum(w.mid()*v.mid() for w, v in zip(weights, vals)) /
                      sum(w.mid() for w in weights)).mid()
            variance = sum(w*(v-center)**2 for w, v in zip(weights, vals)) / sum(weights)
            curvature_bounds.append((low - 4*pi**2*lam - 4*pi**2*variance/temperature).lower())
        floor = min(curvature_bounds)
        require(floor > 1, f"near-arc convexity unresolved in window {window}")
        report[f"29/{denominator}"] = {
            "sufficient_integer_exponent": first, "enumerated_through": 255, "uniform_tail_from": 256,
            "weight_of_67_at_first": (arb(67**first)/sum(p**first for p in PRIMES)).str(19),
            "left_slope_ceiling": left.str(17), "right_slope_floor": right.str(17),
            "near_arc_curvature_floor": floor.str(17), "near_arc_subintervals": len(edges)-1,
            "detuning": detuning.str(16), "wall_distance":wall_distance.str(16),
        }
    z = (7*phases[31] + 99993*phases[67])/100000
    a, b = (arb(k)/CLOCK["D"] for k in CLOCK["WINDOWS"][2])
    upper_left, lower_right = endpoints(z, arb(29)/15, a, b)
    require(upper_left < 0 and lower_right > 0 and low-4*pi**2*lam-3*pi**2/(arb(29)/15)>0,
            "two-prime witness failed")
    return {"ordinal": ORDINAL, "winding": WINDING, "primes": PRIMES, "power_counts": report,
            "31_67_witness": {"counts":[7,99993], "temperature":"29/15",
                              "upper_left": upper_left.str(17), "lower_right":lower_right.str(17)}}


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
