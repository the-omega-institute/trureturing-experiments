"""Exhaust rational finite transports for unequal acute first angles."""

from fractions import Fraction as Q
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path
from sys import argv

from flint import fmpq, fmpq_poly


def scan(denominator_bound):
    model = run_path(str(Path(__file__).with_name("waist-four-four-equal-first-elimination.py")))
    tau = fmpq_poly([0, 1])
    clock_denominator = 1 + tau*tau
    angles = tuple(
        Q(numerator, denominator)
        for denominator in range(2, denominator_bound+1)
        for numerator in range(1-denominator, denominator)
        if gcd(numerator, denominator) == 1
    )

    def reset_terms(start, end, line, angle):
        *_, numerator, denominator = model["arm"](
            start, end, line, fmpq(angle.numerator, angle.denominator), tau)
        numerator, remainder = divmod(numerator, clock_denominator)
        assert not remainder
        return numerator, denominator

    for order, mounting in product((Q(3,14), Q(1,3)), (-1,1)):
        start, end, incoming = model["geometry"](order,mounting,model["exact"])
        left, right = (
            {angle: reset_terms(start,end,line,angle) for angle in angles}
            for line in incoming
        )
        tested = 0
        for first, second in product(angles, repeat=2):
            if abs(first) == abs(second):
                continue
            left_numerator, left_denominator = left[first]
            right_numerator, right_denominator = right[second]
            equation = left_numerator*right_denominator - right_numerator*left_denominator
            assert equation and equation.degree() <= 8, (order,mounting,first,second)
            assert not equation.roots(), (order,mounting,first,second)
            tested += 1
        assert tested == len(angles)*(len(angles)-2)
        if denominator_bound == 24:
            assert tested == 127448
        print(f"{order}, {mounting:+d}, denominator bound {denominator_bound}: "
              f"{tested} ordered pairs, no rational reset root", flush=True)


if __name__ == "__main__":
    scan(int(argv[1]) if len(argv) > 1 else 24)
