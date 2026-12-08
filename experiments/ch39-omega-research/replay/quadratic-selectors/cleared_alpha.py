"""Exact finite cleared-alpha residues in a monic quadratic-cyclotomic quotient.

Python 3.12+, standard library only. See cleared_alpha_proof.md for semantics,
source correspondence, all-input manual proof, resource costs and limits.
CLI: python3 -B cleared_alpha.py N M q
"""

import argparse
import json
import sys

from quadratic_selector import selectors


def _positive(value, name):
    if type(value) is not int:
        raise TypeError(f"{name} must be a built-in integer")
    if value < 1:
        raise ValueError(f"{name} must be positive")


def _trim(poly):
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def _divide_monic(dividend, divisor):
    """Integer monic long division, with the zero polynomial stored as [0]."""
    if not divisor or divisor[-1] != 1:
        raise ValueError("expected a monic divisor")
    r = _trim(list(dividend))
    quotient = [0] * max(1, len(r) - len(divisor) + 1)
    while len(r) >= len(divisor) and r != [0]:
        shift, lead = len(r) - len(divisor), r[-1]
        quotient[shift] = lead
        for i, a in enumerate(divisor):
            r[shift + i] -= lead * a
        _trim(r)
    return _trim(quotient), r


def _exact_divide(dividend, divisor):
    quotient, remainder = _divide_monic(dividend, divisor)
    if remainder != [0]:
        raise ArithmeticError("nonzero remainder in cyclotomic construction")
    return quotient


def _xn_minus_one(n):
    return [-1] + [0] * (n - 1) + [1]


def cyclotomic_data(N: int) -> dict:
    """Fresh integer Phi_N, Q=(X^N-1)/Phi_N, G=Phi_N', U=rem(XQ).

    Coefficients are in increasing degree. Phi and Q are trimmed, monic;
    G and U are padded to m=phi(N). No user-supplied setup or cache is used.
    """
    _positive(N, "N")
    divisors = [d for d in range(1, N + 1) if N % d == 0]
    table = {}
    for d in divisors:
        f = _xn_minus_one(d)
        for e, previous in table.items():
            if d % e == 0:
                f = _exact_divide(f, previous)
        table[d] = f
    phi = table[N]
    m = len(phi) - 1
    complement = _exact_divide(_xn_minus_one(N), phi)
    G = [i * phi[i] for i in range(1, m + 1)]
    U = _divide_monic([0] + complement, phi)[1]
    U += [0] * (m - len(U))
    return {"phi": phi, "complement": complement, "G": G, "U": U}


def _star_z(poly, phi, q):
    """Substitute Z^-1 by inverse companion multiplication, modulo q."""
    m = len(phi) - 1
    if phi[0] not in (-1, 1):
        raise ArithmeticError("cyclotomic constant coefficient is not a unit")
    inverse_z = [-phi[0] * phi[i + 1] % q for i in range(m)]
    h = [0] * m
    for a in reversed(poly):
        constant = h[0]
        h = [((h[i + 1] if i + 1 < m else 0)
              + constant * inverse_z[i]) % q for i in range(m)]
        h[0] = (h[0] + a) % q
    return h


def _patch(poly, scalar, projector, q):
    """scalar + (poly-scalar)*(projector[0]+C*projector[1])."""
    delta = [(a - (scalar if i == 0 else 0)) % q
             for i, a in enumerate(poly)]
    return ([(projector[0] * a + (scalar if i == 0 else 0)) % q
             for i, a in enumerate(delta)]
            + [projector[1] * a % q for a in delta])


def cleared_alpha(N: int, M: int, q: int) -> dict:
    """Return canonical dense residues for every positive built-in N,M,q.

    Each vector is [a_0,...,a_(m-1),b_0,...,b_(m-1)] for a(Z)+C*b(Z)
    in (Z/q)[C,Z]/(C^2-C+M,Phi_N(Z)); every entry is in [0,q).
    A=N+(U-N)e, B=1+(G-1)e; A_star and B_star conjugate BOTH C and Z.
    At actual source parameters A represents N*alpha and B alpha^-1.
    Generic inputs define quotient elements, not a Parameters object.
    """
    for name, value in (("N", N), ("M", M), ("q", q)):
        _positive(value, name)
    setup = cyclotomic_data(N)
    phi, G, U = setup["phi"], setup["G"], setup["U"]
    selected = selectors(M, q)
    e, f = selected["e"], selected["f"]
    return {"schema": "cleared-alpha-v1", "N": N, "M": M, "q": q,
            "degree": len(phi) - 1, "phi": phi, "selector": selected,
            "A": _patch(U, N, e, q), "B": _patch(G, 1, e, q),
            "A_star": _patch(_star_z(U, phi, q), N, f, q),
            "B_star": _patch(_star_z(G, phi, q), 1, f, q)}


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
    sys.set_int_max_str_digits(0)
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("N", "M", "q"):
        parser.add_argument(name, type=_positive_decimal)
    args = parser.parse_args()
    print(json.dumps(cleared_alpha(args.N, args.M, args.q), sort_keys=True))


if __name__ == "__main__":
    main()
