"""Certify a completion of an erased block of ordered base-64 address digits.

Example: python3 robin-erased-address-reader.py 3 66 1 1 1 3465
The default modulus is the largest odd primorial at most 64**depth.
The certificate concerns the gcd with the reported odd modulus.
With --ray-screen, the separate ray_screen status reports whether every
low-gcd completion has strictly positive Robin margin along its zero tail.
"""

import argparse
from bisect import bisect_right
from fractions import Fraction
import json
from math import gcd, isqrt, prod
from pathlib import Path
from runpy import run_path
import sys


seeds = run_path(str(Path(__file__).with_name("robin-cover-seeds.py")))


def layer_support(depth):
    """Return the product of consecutive odd primes up to the layer cap."""
    if depth < 0:
        raise ValueError("depth must be nonnegative")
    cap = 1 << (6 * depth)
    return prod(seeds["initial_primes"](2 * cap)[1:])


def ray_screen(depth, window, modulus):
    """Bound the Euler products of all completions below the gcd certificate threshold."""
    if depth < 1 or not 0 <= window <= depth:
        raise ValueError("ray screen requires depth >= 1 and a window within the depth")
    layer_start = 64**depth
    product_cap = (2 * layer_start - 1) * modulus
    primorials = [1]
    euler_products = [Fraction(2)]
    for p in seeds["initial_primes"](2 * product_cap)[1:]:
        primorials.append(primorials[-1] * p)
        euler_products.append(euler_products[-1] * Fraction(p, p - 1))
    support_index = bisect_right(primorials, layer_start) - 1
    if modulus != primorials[support_index]:
        raise ValueError("ray screen requires the default layer support")

    gcd_cap = min(modulus, isqrt((64**window - 1) * modulus))
    upper = Fraction(0)
    if gcd_cap:
        # Increasing the first primorial loses at most one, larger, prime at the other end.
        first = bisect_right(primorials, gcd_cap) - 1
        last = bisect_right(primorials, product_cap // primorials[first]) - 1
        upper = euler_products[first] * euler_products[last] / euler_products[support_index]
    lower, _ = seeds["ruler_enclosure"](6 * depth, 16 + 2 * depth.bit_length())
    return {"status": "excluded" if upper < lower else "unresolved", "gcd_cap": gcd_cap,
            "euler_upper": str(upper), "ruler_lower": str(lower)}


def convergents(numerator, denominator):
    """Yield the ordinary continued-fraction convergents, including the exact value."""
    older_a, last_a = 0, 1
    older_b, last_b = 1, 0
    while denominator:
        digit, remainder = divmod(numerator, denominator)
        older_a, last_a = last_a, digit * last_a + older_a
        older_b, last_b = last_b, digit * last_b + older_b
        yield last_a, last_b
        numerator, denominator = denominator, remainder


def decode(depth, prefix, window, tail_length, tail, modulus=None):
    prefix_length = depth - window - tail_length
    if min(prefix_length, window, tail_length) < 0:
        raise ValueError("frame lengths must be nonnegative and fit the given depth")
    if prefix <= 0 or prefix.bit_length() != 1 + 6 * prefix_length:
        raise ValueError("prefix must start with sentinel 1 and have the required length")
    if tail < 0 or tail.bit_length() > 6 * tail_length:
        raise ValueError("tail must fit its stated number of base-64 digits")
    if modulus is None:
        modulus = layer_support(depth)
    if modulus <= 0 or modulus % 2 == 0:
        raise ValueError("modulus must be a positive odd integer")

    width = 64**window
    base = prefix * width
    residue = (base + tail * pow(64, -tail_length, modulus)) % modulus
    # Each possible fraction lies within (width - 1)/(2*modulus) of this midpoint.
    for a, b in convergents(2 * residue + width - 1, 2 * modulus):
        if (width - 1) * b**2 >= modulus:
            break  # Subsequent convergent denominators never decrease.
        scaled, remainder = divmod(modulus * a, b)
        x = scaled - residue
        if remainder == 0 and 0 <= x < width:
            q = (base + x) * 64**tail_length + tail
            return {"status": "certified", "modulus": modulus, "q": q, "x": x, "gcd": gcd(q, modulus),
                    "numerator": a, "denominator": b}
    return {"status": "uncertified", "modulus": modulus}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("depth", type=int, help="total number of frames after the sentinel")
    parser.add_argument("prefix", type=int, help="known prefix integer including its sentinel")
    parser.add_argument("window", type=int, help="number of erased frames")
    parser.add_argument("tail_length", type=int, help="number of known frames after the window")
    parser.add_argument("tail", type=int, help="tail integer, with leading zeros allowed")
    parser.add_argument("modulus", nargs="?", type=int, help="positive odd modulus (default: layer support)")
    parser.add_argument("--ray-screen", action="store_true",
                        help="check all low-gcd zero tails using the default modulus and depth >= 1")
    args = parser.parse_args()
    if args.ray_screen and (args.modulus is not None or args.depth < 1):
        parser.error("--ray-screen requires the default modulus and depth >= 1")
    try:
        result = decode(args.depth, args.prefix, args.window, args.tail_length, args.tail, args.modulus)
        if args.ray_screen:
            result["ray_screen"] = ray_screen(args.depth, args.window, result["modulus"])
    except ValueError as error:
        parser.error(str(error))
    print(json.dumps(result))


if __name__ == "__main__":
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)  # Full addresses can exceed the decimal I/O default.
    main()
