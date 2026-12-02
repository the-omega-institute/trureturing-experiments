"""Enclose the Haar means of the seven-row scalar KK vacuum and Newton shifts."""

from collections import Counter
from itertools import product
from math import factorial

from flint import arb, ctx


KK = 2 * 10**16
# Integer hypercharge, weak dimension, color dimension, copies, mass in GeV.
FIELDS = (
    (1, 2, 3, 10, 10**9),
    (-4, 1, 3, 9, 10**9),
    (2, 1, 3, 9, 10**9),
    (-3, 2, 1, 15, 10**9),
    (6, 1, 1, 9, 10**9),
    (1, 2, 3, 2, 0),
    (-4, 1, 3, 1, 0),
)
DIAMETER = 24


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def charged_shells():
    """Enumerate the unique five-coordinate representatives with minimum zero."""
    shells = Counter()
    counts = Counter()
    for first_zero in range(5):
        for before in product(range(1, DIAMETER + 1), repeat=first_zero):
            for after in product(range(DIAMETER + 1), repeat=4 - first_zero):
                winding = (*before, 0, *after)
                diameter = max(winding)
                counts[diameter] += 1
                if winding[2] != winding[3]:
                    length = 5 * sum(x*x for x in winding) - sum(winding)**2
                    shells[length] += 1
    require(counts[0] == 1 and all(
        counts[j] == 20*j**3 + 10*j for j in range(1, DIAMETER + 1)
    ), "complete diameter shells")
    require(min(shells) == 4 and shells[4] == 4, "shortest nonconstant windings")
    return shells


def integral(order, mass, length):
    """Return the full integral of z^(-order-1) exp(-s*z-length/z)."""
    if mass == 0:
        return factorial(order - 1) / length**order
    beta = arb(mass) / KK
    root = length.sqrt()
    return 2 * (beta / root)**order * (2 * beta * root).bessel_k(order)


def report(label, value, lower, upper):
    require(arb(lower) < value < arb(upper), f"{label}: {value.str(15)}")
    print(f"{label} in ({lower}, {upper})")


def main():
    ctx.prec, ctx.threads = 160, 1
    pi = arb.pi()
    multiplicities = Counter()
    for charge, weak, color, copies, mass in FIELDS:
        require(charge != 0, "the Haar average projects onto w3=w4 in every row")
        multiplicities[mass] += weak * color * copies
    require(multiplicities == {0: 15, 10**9: 153}, "complex component count")
    shells = charged_shells()
    print(f"Diameter <= {DIAMETER}: {sum(shells.values())} nonconstant windings")
    means = {}
    for observable, order, factor, bounds in (
        ("V/M^4", 4, 1 / (16 * arb(5).sqrt()), ("0.05376636", "0.05376709")),
        ("H/M^2", 3, -pi / (6 * arb(5).sqrt()), ("-2.011172", "-1.999800")),
    ):
        finite = sum(
            count * copies * integral(order, mass, pi**2 * length / 5)
            for length, count in sorted(shells.items())
            for mass, copies in multiplicities.items()
        )
        # For diameter j, Q* >= j²/2. Dropping the positive mass exponent
        # and integrating decreasing powers bounds all omitted windings.
        omitted = (2**order * factorial(order - 1) * sum(multiplicities.values())
                   / pi**(2 * order)
                   * (arb(20) / ((2*order - 4) * DIAMETER**(2*order - 4))
                      + arb(10) / ((2*order - 2) * DIAMETER**(2*order - 2))))
        means[observable] = factor * (finite + arb(0).union(omitted))
        print(f"  {observable}: normalized tail <= {(abs(factor)*omitted).upper().str(8)}")
        report(f"mean({observable})", means[observable], *bounds)

    carrier = -arb(2).log() / (2 * pi * arb(2).sqrt())
    for observable, bounds in (
        ("V/M^4", ("-0.004194181", "-0.004194124")),
        ("H/M^2", ("0.15599733", "0.15688438")),
    ):
        report(f"m=2 limit for {observable}", carrier * means[observable], *bounds)


if __name__ == "__main__":
    main()
