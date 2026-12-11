#!/usr/bin/env python3
"""Replay the density-clock identities and compatible proper-time tails."""

import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path


def check_clock(x):
    # t=x^4, t_i=1, A=2, Q=1/2. Use
    # W=t^-11/4-(7/6)t^-3, for which M_{1/4}(infinity)=0.
    time = x**4
    moment_quarter = Fraction(2, 3) * (x**-7 - x**-6)
    moment_three_quarter = Fraction(1, 15) - x**-4 + Fraction(14, 15) * x**-5
    moment_five_quarter = Fraction(4, 9) - 2 * x**-2 + Fraction(14, 9) * x**-3
    displacement = (moment_quarter - x**-2 * moment_three_quarter) / 2

    # Independently integrate the metric perturbation along the fluid
    # line. Each tuple is a monomial in x in the displacement u(t).
    metric_terms = (
        (Fraction(-1, 30), -2),
        (Fraction(1, 6), -6),
        (Fraction(-2, 15), -7),
    )
    velocity = sum(coefficient * power * x**(power - 4) / 4
                   for coefficient, power in metric_terms)
    elapsed_variation = sum(4 * coefficient * (x**(power + 4) - 1) / (power + 4)
                            for coefficient, power in metric_terms)
    delay = elapsed_variation - 2 * time * displacement
    shifted_hubble = (displacement + 2 * time * velocity) / (2 * time)

    assert displacement == sum(coefficient * x**power
                               for coefficient, power in metric_terms)
    assert delay == (moment_five_quarter - time * moment_quarter) / 2
    assert shifted_hubble == moment_quarter / (4 * time)
    assert delay - Fraction(2, 9) + Fraction(2, 3) * x**-2 == Fraction(4, 9) * x**-3
    assert shifted_hubble + x**-10 / 6 == x**-11 / 6
    print(f"T={time}, elapsed-time variation={float(delay):.9g}, "
          f"fixed-density Hubble variation={float(shifted_hubble):.9g}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    source = root / "radiation-retarded-compatible-decay" / "README.md"
    assert sha256(source.read_bytes()).hexdigest() == (
        "29ad2cb56d96df56e77ee5eec0a1b799663a14957a53abb8fcdbf7944dddb44b"
    )
    for fourth_root in (1, 2, 3, 8):
        check_clock(Fraction(fourth_root))
    print("Twenty exact density-clock and decay checks passed")


if __name__ == "__main__":
    main()
