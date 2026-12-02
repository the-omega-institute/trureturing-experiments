"""Replay integer prefixes of the registered Gaussian quarter-turn words.

A rule (A, p) sends x to x*A/p when all four coordinates divide by p.
The two words act by right multiplication on integer quaternion states.
Their spin rays give the registered laboratory rotations by conjugation.
"""

import argparse
from math import gcd, lcm


def multiply(left, right):
    w, x, y, z = left
    a, b, c, d = right
    return (w*a - x*b - y*c - z*d, w*b + x*a + y*d - z*c,
            w*c - x*d + y*a + z*b, w*d + x*c - y*b + z*a)


def forward(q):
    return (q, 1)


def inverse(q):
    w, x, y, z = q
    return ((w, -x, -y, -z), sum(k*k for k in q))


def execute(state, word):
    for numerator, denominator in word:
        product = multiply(state, numerator)
        if any(c % denominator for c in product):
            return None
        state = tuple(c // denominator for c in product)
    return state


def quarter_turns(m, n):
    if not (0 < m < n and gcd(m, n) == 1):
        raise ValueError("Use a reduced fraction 0 < m/n < 1")
    u = (1, 1, 0, 0)
    v = (1, 0, 1, 0)
    x = (n, m, 0, 0)
    y = (n, 0, m, 0)
    a_word = [inverse(u), forward(v), forward(u)]
    b_word = [inverse(y), inverse(x), forward(u), forward(v),
              inverse(u), forward(x), forward(y)]
    s = n*n + m*m
    difference = n*n - m*m
    twice_product = 2*m*n
    # The raw multipliers are the quaternions 1-k and 1+v_B.
    a_spin = (1, 0, 0, -1)
    b_numerator = (s*s, -difference*twice_product, twice_product*s, difference**2)
    d = lcm(2, s*s)
    initial = (d, 0, 0, 0)
    expected_a = tuple(d*c for c in a_spin)
    expected_b = tuple((d // (s*s))*c for c in b_numerator)
    actual = [execute(initial, word) for word in (a_word, b_word, a_word+b_word, b_word+a_word)]
    expected = [expected_a, expected_b, multiply(a_spin, expected_b), multiply(expected_b, a_spin)]
    if actual != expected:
        raise ArithmeticError("A prefix guard or ordered endpoint disagrees with the formula")
    # The first prefix of A and the second prefix of B force the stated D.
    first_b = multiply(inverse(y)[0], inverse(x)[0])
    if gcd(*first_b) != 1 or gcd(*inverse(u)[0]) != 1:
        raise ArithmeticError("The lower-bound prefix must be primitive")
    return d, actual


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-denominator", type=int, default=32)
    args = parser.parse_args()
    if args.max_denominator < 2:
        parser.error("--max-denominator must be at least 2")
    d, endpoints = quarter_turns(1, 2)
    if d != 50 or endpoints[-2:] != [(68, 16, 64, -32), (68, -64, 16, -32)]:
        raise ArithmeticError("The half-slope example failed")
    checked = 0
    for n in range(2, args.max_denominator+1):
        for m in range(1, n):
            if gcd(m, n) == 1:
                quarter_turns(m, n)
                checked += 1
    print("m/n = 1/2, least common scalar input", d)
    for name, state in zip(("A", "B", "AB", "BA"), endpoints, strict=True):
        print(name, state)
    print("Reduced slopes checked through denominator", args.max_denominator, checked)


if __name__ == "__main__":
    main()
