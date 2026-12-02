#!/usr/bin/env python3
"""Recheck the density arithmetic and a cosine potential on certified angles."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def check_cosine(d):
    angle = 2 * arb.pi() * d
    force = angle.sin()
    magnitude = abs(angle)
    require(magnitude < 1, "cosine monotonicity interval")
    curvature = magnitude.lower().cos().union(magnitude.upper().cos())
    require(arb("5.86e-7") < abs(force) < arb("5.88e-7"), "nonzero angular force")
    require(curvature > arb("0.999999999999"), "angular curvature")
    return force, curvature


def main():
    ctx.prec, ctx.threads = 192, 1
    lo, hi = map(Fraction, ("93.38e-9", "93.45e-9"))
    density = 2 * (hi - lo)
    require(density == Fraction("1.4e-10"), "density of the two certified bands")
    pi_times_density = arb.pi() * arb(density.numerator) / density.denominator
    require(arb("4.3982297150e-10") < pi_times_density < arb("4.3982297151e-10"),
            "lower limit on K * epsilon / kappa")
    print(f"certified arithmetic band density: {density}")
    print(f"lower limit on K * epsilon / kappa: {pi_times_density.str(14)}")

    lo, hi = arb("93.38e-9"), arb("93.45e-9")
    positive_band = lo.union(hi)
    for sign in (-1, 1):
        force, curvature = check_cosine(sign * positive_band)
        require(sign * force > 0, "force sign on the entire band")
        print(f"band sign {sign:+d}: dV/dtheta={force.str(12)}, d2V/dtheta2={curvature.str(15)}")

    certificate = Path(__file__).with_name("ch39-two-fixed-mass-actual-zeros.py")
    require(
        sha256(certificate.read_bytes()).hexdigest()
        == "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
        "pinned ordinal certificate digest",
    )
    angles = run_path(str(certificate))["angles"]
    examples = []
    for ordinal, d in angles():
        examples.append(ordinal)
        force, curvature = check_cosine(d)
        require(force * d > 0, f"force sign at ordinal {ordinal}")
        if ordinal == 1665780304:
            require(abs(d) < lo, f"outside the joint band at ordinal {ordinal}")
        else:
            require(lo < d < hi, f"inside the positive joint band at ordinal {ordinal}")
        print(f"{ordinal}: dV/dtheta={force.str(12)}, d2V/dtheta2={curvature.str(15)}")
    require(examples == [1665780304, 2852211511], "both expected ordinals")

    epsilon, kappa = arb("5.88e-7"), arb("0.999999999999")
    upper = epsilon / (arb.pi() * kappa)
    require(arb("1.87e-7") < upper < arb("1.88e-7"), "cosine density bound")
    print(f"cosine example upper density bound: {upper.str(12)}")


if __name__ == "__main__":
    main()
