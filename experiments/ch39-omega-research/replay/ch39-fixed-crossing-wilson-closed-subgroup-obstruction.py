#!/usr/bin/env python3
"""Recheck the source bounds and certify the closed-subgroup energy gaps."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path
import subprocess
import sys

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
SOURCES = {
    "ch39-fixed-crossing-wilson-vacuum-energy-competitor.md":
        "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
    "ch39-fixed-crossing-wilson-vacuum-energy-competitor.py":
        "cb0bbc60712f61389b0b8f211ad877a6c36c71bac1f217d9f2fa10929cf67b44",
    "ch39-fixed-crossing-wilson-two-torsion-obstruction.md":
        "bee4e768aa57d9f46c6c524abdc2605fdd757684223e55468687a91d4ab4c5b8",
    "ch39-fixed-crossing-wilson-two-torsion-obstruction.py":
        "69c4a5c198cce1f9e23444b7bf13d49166d07e1a8db3a513932cf78718f54337",
}
TWO_TORSION = "ch39-fixed-crossing-wilson-two-torsion-obstruction.py"


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def replay_source(name):
    # The fixed upstream programs explicitly require assertions.
    output = subprocess.run(
        [sys.executable, "-E", "-B", str(HERE / name)],
        cwd=HERE, capture_output=True, check=True,
    )
    require(not output.stderr, f"Unexpected stderr from {name}: {output.stderr!r}")
    return output.stdout


def check_sources():
    for name, digest in SOURCES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest,
                f"Source SHA-256 mismatch: {name}")
    # The two-torsion program also reruns the source energy certificate
    # and checks its published stdout digest.
    torsion = replay_source(TWO_TORSION)
    require(b"fermion gap / M_KK^4 > 0.03919531\n" in torsion.splitlines(keepends=True),
            "Two-torsion lower bound missing from source replay")


def haar_weight(odd, nontrivial, triple_nontrivial):
    sign = (-1)**odd
    return (6 + 6*sign)*nontrivial + (2 + sign)*triple_nontrivial


def check_weights():
    fields = ((1, 6), (-4, 3), (2, 3), (-3, 2), (6, 1))
    for odd, order in product(range(2), (1, 3, 5, 7, 9)):
        direct = sum(multiplicity*(-1)**(odd*(1+charge))
                     for charge, multiplicity in fields if charge % order)
        weight = haar_weight(odd, order != 1, 3 % order != 0)
        require(direct == weight and 0 <= weight <= 15, (odd, order, direct, weight))
    require(haar_weight(0, True, False) == 12 and
            haar_weight(1, True, False) == 0, "Order-three winding weights")


def rough_short_loss(pi, max_weight):
    cutoff = ball("0.55")

    def integral(length_squared):
        action = pi**2 * length_squared
        z = action / cutoff
        return (-z).exp() * (z**3 + 3*z**2 + 6*z + 6) / action**4

    unit_diameter = sum(comb(5, j) * integral(ball(Fraction(j*(5-j), 5)))
                        for j in range(1, 5))
    # Diameter j>=2: count 20*j^3+10*j, length squared >= j^2/2.
    # Outside the exponential the integral decreases in its action.
    ratio = (arb(3)/2)**3 * (-5*pi**2/(2*cutoff)).exp()
    tail = 180 * integral(arb(2)) / (1-ratio)
    return max_weight * (unit_diameter + tail) / arb(5).sqrt()


def losses(pi):
    short = rough_short_loss(pi, 15)
    require(short < ball("0.00003693"), "Short-time loss for all winding parities")
    frame = ball("0.00005446")
    # From the frame replay: exp(10*s_plus)*Theta_0(10)-1 < 5.060e-6.
    theta_upper = 1 + ball("0.000005060")
    late = 8 * theta_upper / (2 * pi**2 * 10_000**2)
    require(late < ball("0.0000000041"), "Long-time periodic deficit")
    total = short + ball(Fraction(15, 16))*(frame+late)
    require(total < ball("0.00008799"), "Uniform loss")
    return total


def winding_shells(radius, weight):
    shells = Counter()
    for winding in product(range(-radius, radius+1), repeat=4):
        if max(0, *winding) - min(0, *winding) <= radius:
            numerator = 5*sum(x*x for x in winding) - sum(winding)**2
            contribution = weight(winding[2] - winding[3])
            if contribution:
                shells[numerator] += contribution
    return shells


def order_three_shells(radius):
    # Independent representatives with minimum zero in Z^5/Z*(1,1,1,1,1).
    shells = Counter()
    for entries in product(range(radius+1), repeat=5):
        k = entries[2] - entries[3]
        if min(entries) == 0 and k % 2 == 0 and k % 3:
            numerator = sum((x-y)**2 for i, x in enumerate(entries) for y in entries[i+1:])
            shells[numerator] += 12
    return shells


def epstein(shells):
    return sum(count * Fraction(5, length)**4 for length, count in shells.items())


def check_gaps():
    pi = arb.pi()
    kappa = 3 / (arb(5).sqrt()*pi**8)
    loss = losses(pi)
    require(24*kappa / 2**4 - loss > ball("0.00012410"), "Uniform subgroup gap")
    pair = 24 * kappa / ball("0.8")**4
    require(pair-loss > ball("0.0081969"), "Subgroup outside the short line")

    line = winding_shells(3, lambda k: {1: 1, 2: 15, 4: 15}.get(abs(k), 0))
    require(kappa*ball(epstein(line))-loss > ball("0.00374"),
            "Short-line odd order at least five")

    radius = 12
    shells = winding_shells(radius, lambda k: 12 if k % 2 == 0 and k % 3 else 0)
    require(shells == order_three_shells(radius), "The two winding enumerations differ")
    count = sum(shells.values()) // 12
    finite = epstein(shells)
    require(count == 40088 and (finite*10**9)//1 == 8601686653,
            "Order-three shell count or exact rational sum")
    tail = 12*(Fraction(80, radius**4) + Fraction(80, 3*radius**6))
    lower = ball("1.5") * (kappa*ball(finite) - loss*ball("0.8"))
    upper = ball("1.5") * kappa*ball(finite+tail)
    require(lower > ball("0.00171878") and upper < ball("0.00183421"),
            "Order-three energy gap interval")
    print("Haar curvature loss < 0.00008799")
    print("Every nonzero closed subgroup: gap > 0.00012410")
    print("Off short line, odd order: gap > 0.0081969")
    print("On short line, odd order >= 5: gap > 0.00374")
    print("Contains two-torsion: gap > 0.03919531")
    print(f"Order-three windings: {count}, floor(1e9 * finite Epstein sum): {(finite*10**9)//1}")
    print("Unique minimum: order-three short-line subgroup, gap in (0.00171878, 0.00183421)")


def main():
    ctx.prec, ctx.threads = 256, 1
    check_sources()
    check_weights()
    check_gaps()


if __name__ == "__main__":
    main()
