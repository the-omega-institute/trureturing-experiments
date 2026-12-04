"""Exact branch projectors in (Z/q)[c]/(c*c-c+M), for integers M,q >= 1.

API: selectors(M, q) returns JSON-compatible coefficients in basis (1,c),
with e selecting c-divisible local factors and f selecting (1-c)-divisible
local factors. Both are zero on neither-branch factors. See the accompanying
proof for all-input correctness, certificate semantics, costs, and source map.

CLI: python3 -B quadratic_selector.py M q
Only the Python 3.12+ standard library is used. No factoring or source oracle.
"""

import argparse
import json
from math import gcd
import sys


def _multiply(x, y, m, modulus):
    """Multiply coefficient pairs using c^2=c-M; m=M mod modulus."""
    a, b = x
    d, e = y
    return ((a * d - m * b * e) % modulus,
            (a * e + b * d + b * e) % modulus)


def _power_c(m, modulus, exponent):
    result, base = (1, 0), (0, 1)
    while exponent:
        if exponent & 1:
            result = _multiply(result, base, m, modulus)
        exponent >>= 1
        if exponent:
            base = _multiply(base, base, m, modulus)
    return result


def selectors(M: int, q: int) -> dict:
    """Return canonical coefficients and a finite algebraic certificate.

    Inputs must be built-in positive integers (bool is rejected). There is no
    mathematical size cap; finite memory, loading and output costs are paid.
    For q=1 the zero ring has one element, represented by [0,0].
    """
    if type(M) is not int or type(q) is not int:
        raise TypeError("M and q must be built-in integers")
    if M < 1 or q < 1:
        raise ValueError("M and q must be positive")

    B, R = 1, q
    m = M % q
    while (g := gcd(R, m)) > 1:
        B, R = B * g, R // g

    if B == 1:
        e, f = [0, 0], [0, 0]
        a, cpow, D, inverse, weight = 0, (0, 0), 0, 0, 0
    else:
        a = B.bit_length()
        cpow = _power_c(m % B, B, a)
        # star(A+bc)=(A+b)-bc; cpow+star(cpow) is the scalar D.
        A, b = cpow
        D = (2 * A + b) % B
        inverse = pow(D, -1, B)
        eB = (inverse * (A + b) % B, -inverse * b % B)
        fB = (inverse * A % B, inverse * b % B)
        # weight=1 mod B and 0 mod R, including R=1.
        weight = R * pow(R, -1, B) % q
        e = [weight * x % q for x in eB]
        f = [weight * x % q for x in fB]

    return {"schema": "quadratic-selectors-v1", "M": M, "q": q,
            "e": e, "f": f,
            "certificate": {"B": B, "R": R, "a": a,
                            "c_power_mod_B": list(cpow), "D_mod_B": D,
                            "D_inverse_mod_B": inverse,
                            "support_crt_weight": weight}}


def _positive_decimal(text):
    if not text or any(c < "0" or c > "9" for c in text):
        raise argparse.ArgumentTypeError("expected a positive decimal integer")
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError("expected a positive decimal integer")
    return value


def main():
    if sys.version_info < (3, 12):
        raise SystemExit("Python 3.12+ is required")
    # Support every finite decimal input, with its actual parsing/output cost.
    sys.set_int_max_str_digits(0)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("M", type=_positive_decimal)
    parser.add_argument("q", type=_positive_decimal)
    args = parser.parse_args()
    print(json.dumps(selectors(args.M, args.q), sort_keys=True))


if __name__ == "__main__":
    main()
