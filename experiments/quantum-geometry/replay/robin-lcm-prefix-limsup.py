"""Read the three-label LCM precision limsup Z from a finite blueprint prefix."""

import argparse
from fractions import Fraction
from itertools import count
from pathlib import Path
from runpy import run_path


arithmetic_substep = run_path(str(Path(__file__).with_name(
    "robin-blueprint-period-sieve.py"
)))["arithmetic_substep"]


def compare_exponential(tau, lower, upper):
    """Compare [lower, upper] against exp(tau), where 0 < tau <= 1/2."""
    partial = Fraction(1)
    term = Fraction(1)
    for k in count(1):
        term *= tau / k
        partial += term
        # After the first omitted term every successive ratio is at most 1/2.
        ceiling = partial + 2 * term * tau / (k + 1)
        if upper <= partial:
            return -1, partial, ceiling
        if lower >= ceiling:
            return 1, partial, ceiling
        if lower <= partial and ceiling <= upper:
            return 0, partial, ceiling
        # exp(nonzero rational) is irrational, so the endpoints cannot tie.


def certificate(prefix):
    """Return Z and a rational certificate for all continuations of this prefix."""
    offsets = [0, 1, 2]
    addresses = [1, 1, 1]
    first_corner = None
    for index, branch in enumerate(prefix, 1):
        if branch not in "0123":
            raise ValueError("each blueprint substep must be a digit from 0 to 3")
        for label, offset in enumerate(offsets):
            digit, offsets[label] = arithmetic_substep(int(branch), offset)
            addresses[label] = 4 * addresses[label] + digit
        if first_corner is None and branch != "0":
            first_corner = index
    if first_corner is None:
        return None, {"reason": "no corner in prefix"}

    # The first corner fixes the order. For slopes 1 < v < 2, the
    # least tail of U_H-v*U_L repeats (1,2), and the largest repeats (2,0).
    high = addresses.index(max(addresses))
    low = addresses.index(min(addresses))
    lower = Fraction(3 * addresses[high] + 1, 3 * addresses[low] + 2)
    upper = Fraction(3 * addresses[high] + 2, 3 * addresses[low])
    tau = Fraction(1, 2 if first_corner == 1 else 4**first_corner)
    sign, exp_low, exp_high = compare_exponential(tau, lower, upper)
    base = 2 if first_corner == 1 else 2 * first_corner + 1
    value = {0: None, 1: base, -1: base + 1}[sign]
    return value, {
        "d": first_corner, "H": high, "L": low, "q_H": addresses[high],
        "q_L": addresses[low], "ratio_lower": lower, "ratio_upper": upper,
        "tau": tau, "exp_lower": exp_low, "exp_upper": exp_high,
    }


def display(value):
    if isinstance(value, Fraction):
        return f"{display(value.numerator)}/{display(value.denominator)}"
    if isinstance(value, int) and value.bit_length() > 4096:
        return hex(value)
    return str(value)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", nargs="*", help="blueprint substeps, 0=center and 1,2,3=corners")
    args = parser.parse_args()
    examples = {"000": None, "001": None, "100": 3, "111111": 2, "001111": 7, "001211": 8}
    for prefix in args.prefix or examples:
        try:
            z, proof = certificate(prefix)
        except ValueError as error:
            parser.error(str(error))
        if not args.prefix:
            assert z == examples[prefix], (prefix, z)
        print(f"prefix={prefix!r} Z={z if z is not None else 'pending'}")
        print("  " + " ".join(f"{key}={display(val)}" for key, val in proof.items()))


if __name__ == "__main__":
    main()
