#!/usr/bin/env python3
"""Exact symbolic algebra controls only for CKP right-angled volume proof.
Not an analytic, Ricci-flow, topology, or formal proof verifier.
Requires Python 3 and SymPy.
"""
import sympy as s

# Hermite q has prescribed inward/outward correction derivatives a,b.
u, a, b = s.symbols("u a b")
q = a*(u**3 - 2*u**2 + u) + b*(u**3 - u**2)
endpoints = [q.subs(u, 0), q.subs(u, 1),
             s.diff(q, u).subs(u, 0), s.diff(q, u).subs(u, 1)]
assert endpoints == [0, 0, a, b]

# Optional normal derivative coordinate correction at either graph boundary.
fx, fz, width, lam = s.symbols("fx fz width lam")
lam = width/(1 + fx**2 + fz**2)
vec = s.Matrix([-lam*fx, width-lam*(fx**2+fz**2), -lam*fz])
normal = lam*s.Matrix([-fx, 1, -fz])
assert all(s.simplify(x) == 0 for x in vec-normal)
assert s.simplify(vec.dot(s.Matrix([1, fx, 0]))) == 0
assert s.simplify(vec.dot(s.Matrix([0, fz, 1]))) == 0

# Unnormalized Ricci flow volume V'=-Ravg V; parabolic rescaling in 3D.
t, Ravg = s.symbols("t Ravg")
V = s.Function("V")(t)
Vscaled = (1+4*t)**(-s.Rational(3,2))*V
D = s.diff(Vscaled,t).subs(s.diff(V,t), -Ravg*V)
target = -(1+4*t)**(-s.Rational(3,2))*(Ravg+6/(1+4*t))*V
assert s.simplify(D-target) == 0

# Warped product dt^2+a(t)^2 g_flat, l=a'/a.
l, lp = s.symbols("l lp")
K_tangential = -l**2
K_radial = -lp-l**2
R = 2*(K_tangential + 2*K_radial)
assert s.expand(R) == -6*l**2-4*lp

print("PASS: 4 Hermite endpoint identities; normal-vector/tangent orthogonality; exact rescaled-volume derivative; warped flat torus scalar identity.")
print("Scope: exact symbolic algebra only; no analytic convergence, topology, priority, or Lean verification.")
