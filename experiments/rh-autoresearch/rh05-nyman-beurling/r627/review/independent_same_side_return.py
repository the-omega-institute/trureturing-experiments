"""Exact finite controls for the complete reciprocal same-side level return.

The free symbol ell stands for log(b/a).  Checking its coefficient exactly
avoids treating numerical logarithm evaluation as a proof of the return.
Polynomial sources test the operator algebra, not the infinite Phi realization.
"""
from fractions import Fraction as F
import json
from pathlib import Path

checks = 0


def check(condition):
    global checks
    assert condition
    checks += 1


def value(coeffs, t):
    return sum((c * t**j for j, c in enumerate(coeffs)), F(0))


def integral(coeffs, j, t):
    return sum((c * t ** (i + j + 1) / (i + j + 1)
                for i, c in enumerate(coeffs)), F(0))


def operator(coeffs, t):
    return t**3 * value(coeffs, t) - 6 * integral(coeffs, 2, t) + 2 * t * integral(coeffs, 1, t)


def J(coeffs, t):
    return -6 * integral(coeffs, 2, t) / t + 2 * integral(coeffs, 1, t)


for q in range(2, 23):
    for q0 in range(1, q):
        B, Q = 5 * q + q0, 4 * q + q0
        check(B == Q + q)
        for w in [F(204, 1000), F(206, 1000), F(5, 24), F(208, 1000)]:
            v = (5 * w - 1) / (1 - 4 * w)
            t = v / (1 + F(Q, B) * v)
            check(F(q, B) + 1 / t == 1 + 1 / v)
            check(F(2, 25) < t < F(1, 4))
        t0 = F(B, 24 * q + 5 * q0)
        check(F(q, B) + 1 / t0 == 5)

sources = [
    [F(1, 6)],
    [F(1, 10), F(-1, 7)],
    [F(-1, 8), F(1, 11), F(1, 13)],
    [F(1, 9), F(-1, 17), F(1, 23), F(-1, 29)],
]
for a in [F(9, 100), F(1, 8), F(1, 6), F(1, 5), F(23, 100)]:
    for gap in [F(1, 1000), F(1, 10**6), F(1, 10**20), F(1, 10**80)]:
        b = a + gap
        check(F(2, 25) < a < b < F(1, 4))
        for coeffs in sources:
            Ra, Rb = operator(coeffs, a), operator(coeffs, b)
            Ja, Jb = J(coeffs, a), J(coeffs, b)
            check(Ra / a == a * a * value(coeffs, a) + Ja)
            check(Rb / b == b * b * value(coeffs, b) + Jb)
            tau = gap / (a * b)
            source_secant = (value(coeffs, a) - value(coeffs, b)) / tau
            B = 7
            delta0 = F(1, 8)
            Ua = delta0 * (a / 3 + a*a / 2)
            Ub = delta0 * (b / 3 + b*b / 2)
            Ka, Kb = Ua / a, Ub / b
            check(abs(Kb - Ka) <= 2 * delta0 * gap / b)
            for ell in [F(0), F(1), F(-3, 7)]:
                M = a*b / (2*B) - a*b*ell/gap + (a*Ub-b*Ua)/gap - (a*Rb-b*Ra)/gap
                result = M/a**2 + b/a * (ell/gap - F(1, 2*B) - (Kb-Ka)/gap
                        + (a+b)*value(coeffs,b) + (Jb-Ja)/gap)
                check(result == source_secant)
            # C=1 bounds each polynomial on [0,1/4].
            check(abs(Jb-Ja) <= 3*(b*b-a*a))
            check(abs((Rb-Ra)/gap + b*b/a*source_secant) <= 8*b*b)
            # The owner's alternative secant uses a^3, not b^3, at the terminal.
            int_kernel = 2*b*(integral(coeffs, 1, b)-integral(coeffs, 1, a)) - 6*(integral(coeffs, 2, b)-integral(coeffs, 2, a))
            Kab = (a*a+a*b+b*b)*value(coeffs,b) + int_kernel/gap + 2*integral(coeffs,1,a)
            check((Rb-Ra)/gap == -a*a/b*source_secant + Kab)
            check(abs(Kab) <= 8*b*b)

for t in [F(1, 100), F(1, 10), F(1, 4), F(1)]:
    check(operator([F(7, 13)], t) == 0)

# Independent coarse endpoint substitution, C<1/4, delta0<1/4, B>=1.
coarse = F(625, 16) + F(25, 16) + F(25, 4) + F(25, 16)
check(coarse == F(775, 16))
check(coarse < 49)


def bernoulli2(x):
    u = x - x.numerator // x.denominator
    return u*u-u+F(1,6)


# Literal physical cutoff and global periodic B2 Lipschitz controls.
for B in [7, 31, 107]:
    for a, b in [(F(1,8), F(1,8)+F(1,10**k)) for k in [3,6,20]]:
        physical_gap = (b-a)/(B*B)
        reciprocal_gap = (b-a)/(a*b)
        N = -((-F(1,2)/physical_gap).numerator // (-F(1,2)/physical_gap).denominator)
        check(F(1,2) <= N*physical_gap < 1)
        check(N < 1/physical_gap)
        check(reciprocal_gap == B*B*physical_gap/(a*b))
        check(1/(4*N*reciprocal_gap) <= a*b/(2*B*B))
for x in [F(-7,5), F(0), F(5,3), F(5), F(51,10)]:
    for gap in [F(1,7), F(1,10**5), F(1,10**30)]:
        y = x+gap
        subtotal = F(0)
        harmonic = F(0)
        for n in range(1,31):
            difference = bernoulli2(n*y)-bernoulli2(n*x)
            check(abs(difference) <= F(1,4))
            check(abs(difference) <= n*gap)
            subtotal += difference/(n*n)
            harmonic += F(1,n)
            check(abs(subtotal) <= harmonic*gap)

result = {
    "assertions": checks,
    "arithmetic": "exact Fraction",
    "coarse_uniform_return_error_upper_bound": str(coarse),
    "scope": "operator/common-level algebra and coordinate controls; no infinite reconstruction or actual root-pair certificate",
}
Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps(result, indent=2))
