"""Exact checks for the labeled cumulative-clock mesh construction."""

import sympy as sp


C, w, sign = sp.symbols('C w sign', real=True)
B = 1 - C**2
H = (1 + C)**2 / 4
U = H + 3 * w**2
V = H + (1 + 2 * C**2) * w**2 + 2 * sign * C * B * w + B**2 / 2
assert U.subs(w, -w) == U
assert sp.expand(V.subs({w: -w, sign: -sign}) - V) == 0
assert sp.expand(V - V.subs(w, -w) - 4 * sign * C * B * w) == 0
assert sp.expand(V - U - B * (2 * sign * C * w - 2 * w**2 + B / 2)) == 0

# At distance d from the seam, z=sin(pi*d) parametrizes the even geometry.
z, d = sp.symbols('z d', real=True)
near_seam = (1 - z**2) / (1 + z**2)
g = (C * B / (2 * sp.sqrt(1 - V.subs(w, 0) / 9))).subs(C, near_seam)
series = sp.series(g, z, 0, 4).removeO()
assert series == 3 * sp.sqrt(2) * z**2 / 2
assert sp.expand(series.subs(z, sp.pi * d)).coeff(d, 2) == 3 * sp.pi**2 / sp.sqrt(2)

# Two half-cell tents with matching shapes have this common unscaled area.
h, x, ratio = sp.symbols('h x ratio', positive=True)
half_cell_area = sp.integrate(x / 4, (x, 0, h / 4)) + sp.integrate(
    (h / 2 - x) / 4, (x, h / 4, h / 2)
)
assert half_cell_area == h**2 / 64
assert sp.expand((1 - ratio) * half_cell_area).coeff(ratio, 1) == -h**2 / 64
print('PASS. Lapse symmetry, seam weight coefficient, and exact half-cell tent area.')
