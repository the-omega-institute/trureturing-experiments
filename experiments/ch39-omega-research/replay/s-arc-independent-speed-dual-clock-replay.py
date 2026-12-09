"""Verify the two-clock rescheduling equations and the positivity of the outer drive."""

from sympy import Rational, diff, simplify, symbols


C, w, sigma = symbols("C w sigma", real=True)
H = (1+C)**2/4
B = 1-C**2
Q = C*w+sigma*B/2
r = H+3*Q**2
K = w**2+H/4-Q**2/4
assert simplify(r/4+3*K-(H+3*w**2)) == 0
assert simplify(3*r/4+K-(H+w**2+2*Q**2)) == 0

for sign in (-1, 1):
    expression = K.subs(sigma, sign)
    vertex = sign*C*B/(2*(4-C**2))
    assert simplify(diff(expression,w).subs(w,vertex)) == 0
    minimum = H/4-B**2/(4*(4-C**2))
    assert simplify(expression.subs(w,vertex)-minimum) == 0
    assert simplify(expression-minimum-(1-C**2/4)*(w-vertex)**2) == 0
assert simplify(H*(4-C**2)-B**2-(1+C)**2*C*(2-Rational(5,4)*C)) == 0
assert simplify(r.subs({C:0,sigma:1})-1) == 0
assert simplify(K.subs({C:0,sigma:1})-w**2) == 0
print("PASS. Independent planar timing matches both Berger readings with the stated positive outer rate.")
