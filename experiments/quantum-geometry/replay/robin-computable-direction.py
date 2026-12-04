"""Generate frames of the computable direction from §30.12 (python-flint 0.9).

A certificate contains n, a rigorous lower bound for sigma(n), and the Arb
precision at which the upper endpoint of the Robin margin is strictly negative.
"""
import argparse
from itertools import count, islice
from math import isqrt
import sys

from flint import arb, ctx


def trials():
    """Revisit each candidate with unbounded divisor and precision budgets."""
    for diagonal in count():
        for index in range(diagonal + 1):
            yield index, diagonal - index + 1


def certificate(n, effort):
    if n <= 5040:
        return None
    sigma_lower = 0
    for divisor in range(1, min(effort, isqrt(n)) + 1):
        quotient, remainder = divmod(n, divisor)
        if remainder == 0:
            sigma_lower += divisor
            if quotient != divisor:
                sigma_lower += quotient
    bits = 64 + effort
    with ctx.workprec(bits):
        upper = arb.const_euler().exp() * arb(n).log().log() - arb(sigma_lower) / n
        if upper < 0:
            return n, sigma_lower, bits
    return None


def extension(index):
    """All nonempty suffixes in order of length, then numerical value."""
    length, size = 1, 64
    while index >= size:
        index -= size
        length += 1
        size *= 64
    return length, index


def gates(report, prefix=()):
    address, depth = 1, 0
    for digit in prefix:
        address = 64 * address + digit
        depth += 1
        yield digit
    global_trials = trials()
    activated = False
    for stage in count(1):
        address = 64 * address + 63
        depth += 1
        yield 63
        zeros = stage * depth
        for _ in range(zeros):
            address *= 64
            depth += 1
            yield 0

        if not activated:
            index, effort = next(global_trials)
            evidence = certificate(5041 + index, effort)
            if evidence is None:
                continue
            report("global", evidence)
            activated = True

        for index, effort in trials():
            length, suffix = extension(index)
            candidate = (address << (6 * length)) + suffix
            evidence = certificate(candidate, effort)
            if evidence is not None:
                report("extension", evidence)
                for position in reversed(range(length)):
                    yield (suffix >> (6 * position)) & 63
                address = candidate
                depth += length
                break


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frames", type=int, default=24)
    parser.add_argument("--prefix", type=int, nargs="*", default=[], metavar="GATE")
    args = parser.parse_args()
    if args.frames < 0:
        parser.error("--frames must be nonnegative")

    if any(digit < 0 or digit >= 64 for digit in args.prefix):
        parser.error("prefix gates must be in 0..63")

    def report(kind, evidence):
        n, sigma_lower, bits = evidence
        print(f"{kind} certificate n={n:#x} sigma_lower={sigma_lower:#x} bits={bits}",
              file=sys.stderr)

    for digit in islice(gates(report, args.prefix), args.frames):
        print(digit, flush=True)


if __name__ == "__main__":
    main()
