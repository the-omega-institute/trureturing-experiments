"""Verify the forward two-clock elimination and endpoint-rest obstruction."""

from sympy import Rational, limit, pi, simplify, sqrt, symbols


C, w, sigma = symbols("C w sigma", real=True)
H = (1 + C)**2 / 4
B = 1 - C**2
outer_rate_squared = w**2 + (H - Rational(1, 4)) / 3
s_throat = H + w**2 + 2*(C*w + sigma*B/2)**2
outer_throat = Rational(3, 4) + outer_rate_squared
assert simplify(s_throat - outer_throat - 2*((C*w+sigma*B/2)**2-(1-H)/3)) == 0

selected = (sqrt((1 - H) / 3) - B/2)/C
assert limit(selected, C, 0, dir="+") == -Rational(1, 6)
assert simplify((1-H)/3 + (C - 1)*(C + 3)/12) == 0
print("PASS. Forward two-clock equality forces a nonzero S-arc endpoint fibre rate.")

A_squared = (1-H)/3
assert simplify(A_squared - (Rational(1, 2)-C/4)**2 - C*(4-7*C)/48) == 0
assert simplify(A_squared - (B/2)**2 + C*(2-5*C+3*C**3)/12) == 0
assert Rational(1, 16) + Rational(5, 196) < Rational(9, 100)
integral_ceiling = pi/3 * Rational(3, 10) + 2*pi/3 * Rational(1, 2)
assert simplify(pi/2-integral_ceiling) == pi/15
print("PASS. Two forward clock histories force a signed endpoint gap of at least pi/15.")

k = symbols("k", positive=True)
lambda_value = k**2-1
outer_rate_squared = w**2 + (H-Rational(1, 4))/k**2
s_throat = H+w**2+lambda_value*(C*w+sigma*B/2)**2
outer_throat = Rational(1, 4)+outer_rate_squared+lambda_value/4
general_rhs = Rational(1, 4)-(H-Rational(1, 4))/k**2
assert simplify(s_throat-outer_throat-lambda_value*((C*w+sigma*B/2)**2-general_rhs)) == 0
assert simplify(general_rhs.subs(C, 1)-(k**2-3)/(4*k**2)) == 0
print("PASS. The general anisotropy equation reduces continuous two-clock matching to k²=3 outside the isotropic case.")
