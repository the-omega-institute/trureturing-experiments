"""Full-window degree-six alias at B/z=.007901137. Exact decimal inputs; outward Arb checks.

Moment and interval-cover method adapted from the designated
native-prime-tail-degree-five-alias.py. No optimizer output is trusted.
"""
from fractions import Fraction
from math import comb, factorial
import json
from flint import arb, acb, ctx


def raw_error(k, p, u):
    def moment(j):
        return arb(factorial(j)) / p**(j + 1)

    def derivative(j):
        ans = (p + arb('2.02')) * moment(k + j) + p * u * moment(k + j + 1)
        if k:
            ans += k * moment(k + j - 1)
        return ans

    return u * (derivative(2) / 32 + p * moment(k + 2) / 2
                + 10 * (derivative(0) + u * derivative(1)))


def main():
    ctx.prec = 192
    pairs = [('0.91137375169632', '0.04139233924841'), ('-0.28393931937155', '-0.04014656897890'), ('-0.03025676879272', '-0.11439315684750'), ('0.03754510660306', '-0.03022535385071'), ('0.01747307005945', '0.00895214760237'), ('-0.00043121399180', '0.00798529908305'), ('-0.00304210023960', '0.00116445323311')]
    c = [acb(a, b) for a, b in pairs]
    R = arb('.09650093')
    exact_norm = sum(Fraction(x)**2 + Fraction(y)**2 for x, y in pairs)
    assert exact_norm < Fraction('.931334')
    # Independent exact-rational normalization check for this testing basis.
    laguerre = [[Fraction((-2)**k * comb(j, k), factorial(k))
                 for k in range(j + 1)] for j in range(7)]
    for j, v in enumerate(laguerre):
        for k, w in enumerate(laguerre):
            gram = sum(x * y * Fraction(factorial(a + b), 2**(a + b))
                       for a, x in enumerate(v) for b, y in enumerate(w))
            assert gram == int(j == k)

    def residual(s):
        den = acb(2, -s)
        w = acb(0, -s) / den
        P = acb(0)
        for coefficient in reversed(c):
            P = P * w + coefficient
        return abs(1 / acb(1, -s) - 2 * P / den)

    def cover(l, r, depth=0):
        box = arb(str(l)).union(arb(str(r)))
        if residual(box) < R:
            return 1, depth
        assert depth < 28, (str(l), str(r), depth)
        m = (l + r) / 2
        n1, d1 = cover(l, m, depth + 1)
        n2, d2 = cover(m, r, depth + 1)
        return n1 + n2, max(d1, d2)

    leaves, depth = cover(Fraction('.00999'), Fraction('2.01001'))
    degree = 6
    a = [sum((-2)**k * comb(j, k) * c[j] for j in range(k, degree + 1))
         / factorial(k) for k in range(degree + 1)]
    u = arb('1e-8')
    e1 = raw_error(0, 1, u)
    e2 = raw_error(0, 2, u)
    assert e1 < 1 and e2 < arb('.5')
    errors = [(raw_error(k, 2, u) + e2 * arb(factorial(k)) / 2**k)
              / (arb('.5') - e2) for k in range(13)]
    transform = sum(abs(v) * errors[k] for k, v in enumerate(a))
    norm = sum(abs(v) * abs(w) * errors[j + k]
               for j, v in enumerate(a) for k, w in enumerate(a))
    norm0 = sum(abs(v)**2 for v in c)
    envelope = 2 * e1 / (1 - e1)
    # The same raw estimate with k=1, p=1, s=0 is safely bounded by
    # raw_error using |s|<=2.02. It controls the entire first moment.
    first_moment = (1 + raw_error(1, 1, u)) / (1 - e1)
    assert first_moment < arb('1.002')
    b = arb('.007901137')
    cap = arb.pi() * b / (1 + b / 2) - arb('.004') + arb('.004') * u
    assert 0 < cap < arb.pi()
    A = 2 * (cap / 2).sin()
    assert (2 * arb.pi() + arb('.004')) * first_moment < arb('6.4')
    coefficient = A * (norm0 + norm).sqrt()
    amplitude = A * (R + envelope + transform) + arb('6.4') * u
    cm = arb('.02') - coefficient
    am = arb('.002') - amplitude
    assert cm > arb('5e-10'), cm
    assert am > arb('5e-10'), am
    delta = 2 * arb.pi() / (1 + b / 2) * u
    # h0=1.01-Delta, h1=1.01, g=1; both physical windows covered.
    assert arb('.01') - delta - arb('.002') * u > arb('.00999')
    assert arb('2.01') + arb('.002') * u < arb('2.01001')
    assert 0 < delta < 1
    assert arb.pi() / (1 + b / 2) > arb('.027')
    result = dict(status='PASS', degree=degree, band='.007901137',
                  coefficients=pairs, residual_bound='.09650093',
                  interval=['.00999', '2.01001'], cover_leaves=leaves,
                  cover_max_depth=depth, squared_limiting_norm=str(norm0),
                  exact_squared_limiting_norm=str(exact_norm),
                  norm_error=str(norm), transform_error=str(transform),
                  raw_envelope_error=str(e1), envelope_error=str(envelope),
                  raw_mass_error=str(e2), phase_cap=str(cap), chord_cap=str(A),
                  difference_coefficient_norm=str(coefficient),
                  difference_amplitude=str(amplitude),
                  coefficient_margin=str(cm), amplitude_margin=str(am))
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
