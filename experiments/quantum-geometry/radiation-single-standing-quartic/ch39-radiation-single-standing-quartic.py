"""Exact Fourier and Sturm replay for the one-standing-mode quartic.

Run with Python 3. The optional argument selects the pinned #2241 jet.
All polynomial arithmetic and all root counts are exact.
"""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import zip_longest
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


JET_SHA = "b9d29af85a2245c662c3763185a30299c507f0bef191d4ebb9c100fa8d86215c"
# Powers of W in ascending order. Each row gives coefficients in ascending X.
ROWS = (
    (0, 46656, 149202, -35640),
    (0, 0, 99792, 16632),
    (0, -75168, -3240, -2160),
    (0, -6912, -1728, 48),
    (2592, -288, 144, 16),
)
NORMALIZATION = 16 * 93312


def polynomial(values):
    result = list(values)
    while result and not result[-1]:
        result.pop()
    return tuple(result)


def scale(poly, factor):
    return polynomial(factor * value for value in poly)


def add(left, right):
    return polynomial(
        a + b for a, b in zip_longest(left, right, fillvalue=0)
    )


def multiply(*polynomials):
    output = (1,)
    for poly in polynomials:
        if not poly or not output:
            return ()
        result = [0] * (len(output) + len(poly) - 1)
        for i, a in enumerate(output):
            for j, b in enumerate(poly):
                result[i + j] += a * b
        output = polynomial(result)
    return output


def linear_combination(*terms):
    result = ()
    for poly, factor in terms:
        result = add(result, scale(poly, factor))
    return result


def evaluate(poly, x):
    result = 0
    for coefficient in reversed(poly):
        result = result * x + coefficient
    return result


def derivative(poly):
    return polynomial(i * coefficient for i, coefficient in enumerate(poly) if i)


def remainder(left, right):
    current = list(map(Q, left))
    while len(current) >= len(right):
        offset = len(current) - len(right)
        ratio = current[-1] / right[-1]
        for i, coefficient in enumerate(right):
            current[offset + i] -= ratio * coefficient
        current = list(polynomial(current))
    return tuple(current)


def primitive(poly):
    if not poly:
        return ()
    denominator = lcm(*(Q(coefficient).denominator for coefficient in poly))
    integers = [int(coefficient * denominator) for coefficient in poly]
    divisor = gcd(*integers)
    return tuple(coefficient // divisor for coefficient in integers)


def sturm(poly):
    chain = [primitive(poly), primitive(derivative(poly))]
    while chain[-1]:
        next_poly = scale(remainder(chain[-2], chain[-1]), -1)
        chain.append(primitive(next_poly))
    return chain[:-1]


def sign_variations(values):
    nonzero = [value > 0 for value in values if value]
    return sum(left != right for left, right in zip(nonzero, nonzero[1:]))


def variations_at(chain, x):
    return sign_variations(evaluate(poly, x) for poly in chain)


def variations_at_infinity(chain, *, plus):
    return sign_variations(poly[-1] * (1 if plus else (-1)**(len(poly) - 1))
                           for poly in chain)


def quartic_at(x):
    return tuple(evaluate(row, x) for row in ROWS)


def discriminant():
    # For a W^4 + b W^3 + c W^2 + d W + e, use the classical I,J convention.
    e, d, c, b, a = ROWS
    invariant_I = linear_combination((multiply(a, e), 12), (multiply(b, d), -3), (multiply(c, c), 1))
    invariant_J = linear_combination(
        (multiply(a, c, e), 72),
        (multiply(b, c, d), 9),
        (multiply(a, d, d), -27),
        (multiply(b, b, e), -27),
        (multiply(c, c, c), -2),
    )
    discriminant_27 = linear_combination(
        (multiply(invariant_I, invariant_I, invariant_I), 4), (multiply(invariant_J, invariant_J), -1)
    )
    assert discriminant_27[:3] == (0, 0, 0) and len(discriminant_27) == 19
    assert all(coefficient % 27 == 0 for coefficient in discriminant_27)
    reduced = primitive(discriminant_27[3:])
    positive_factor = Q(discriminant_27[3], 27 * reduced[0])
    assert positive_factor > 0 and len(reduced) == 16
    print(f"Discriminant equals {positive_factor} X^3 times the primitive polynomial.")
    print(reduced)
    return reduced


def check_sturm():
    reduced = discriminant()
    chain = sturm(reduced)
    assert len(chain[-1]) == 1
    print(f"Discriminant Sturm variations at zero and +infinity {variations_at(chain, 0)}, "
          f"{variations_at_infinity(chain, plus=True)}.")
    assert variations_at(chain, 0) - variations_at_infinity(chain, plus=True) == 3
    isolators = ((Q("0.109821495"), Q("0.109821498")),
                 (Q("0.112300853"), Q("0.112300857")),
                 (Q("9.324965481"), Q("9.324965484")))
    for lower, upper in isolators:
        assert evaluate(reduced, lower) * evaluate(reduced, upper) < 0
        assert variations_at(chain, lower) - variations_at(chain, upper) == 1
        print(f"One positive discriminant root in ({float(lower):.9f}, {float(upper):.9f}).")

    # The leading coefficient in W is 16 times the positive momentum-ray polynomial.
    for x, expected in ((Q(1, 16), 0), (Q(111, 1000), 2), (Q(1), 4), (Q(10), 2)):
        quartic = quartic_at(x)
        assert quartic[-1] == 16 * (x**3 + 9*(x - 1)**2 + 153) > 0
        root_chain = sturm(quartic)
        assert len(root_chain[-1]) == 1
        count = variations_at_infinity(root_chain, plus=False) - variations_at_infinity(root_chain, plus=True)
        assert count == expected
        if expected == 0:
            assert quartic[0] > 0
        else:
            assert any(evaluate(quartic, Q(w, 16)) < 0 for w in range(-192, 193))
        print(f"At X={x}, real roots of the binary-quartic section {count}.")


def check_trace(fixture):
    examples = (
        (1, Q(1), Q(1), Q(1)),
        (1, Q(3, 2), Q(2), Q(5, 4)),
        (1, Q(143, 47), Q(1), Q(8, 9)),
        (2, Q(2, 3), Q(7, 5), Q(9, 7)),
        (3, Q(5, 2), Q(1, 3), Q(3, 2)),
    )
    count = 0
    for wave, a, h, mass_squared in examples:
        background = fixture["Slice"](a, h, mass_squared)
        x = (wave / (a * h))**2
        momentum_scale = background.mass_volume * h
        cosine = fixture["cosine"]({wave: 1})
        for A, W in ((0, 1), (1, 0), (1, 1), (1, -1), (1, 2), (1, -2), (Q(3, 7), -Q(5, 8))):
            B = W + x*A/2
            trace = fixture["solve_trace_jet"](background, A*cosine, B*momentum_scale*cosine)
            expected = sum(coefficient * A**(4-j) * W**j for j, coefficient in enumerate(quartic_at(x)))
            assert NORMALIZATION * trace[4].mean() / momentum_scale == expected
            count += 1
    print(f"The shifted binary quartic matches {count} exact Fourier inputs at five backgrounds.")


def main():
    adjacent = Path(__file__).resolve().parent.parent
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "quartic_jet", nargs="?", type=Path,
        default=adjacent / "marked-radiation-quartic-jet/ch39-marked-radiation-quartic-jet.py",
    )
    path = parser.parse_args().quartic_jet
    if sha256(path.read_bytes()).hexdigest() != JET_SHA:
        raise ValueError(f"Unexpected SHA-256 for {path}")
    check_sturm()
    check_trace(run_path(str(path)))


if __name__ == "__main__":
    main()
