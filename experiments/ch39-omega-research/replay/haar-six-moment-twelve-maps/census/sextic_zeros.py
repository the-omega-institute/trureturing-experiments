"""Second proof (section 3 of the review), step 2: where the four polynomials p1..p4 vanish together.
Checks, with code written separately from review/:
  1. on each of the sixteen lines given by one condition of {d=0, a=0, d=a, d=-a} and one of {c=0, b=0, b=c, b=-c},
     p1 = p2 = 0 and (p3, p4) are the polynomials of the table in the review (symbolic expansion);
  2. p1+p2 and p1-p2 factor as stated, so every common zero lies on one of those sixteen lines;
  3. among all integer rays with coordinates of absolute value at most 6 (12768 rays), the common zeros are exactly
     the rays on the four lines {b=c, d=0}, {a=0, b=-c}, {c=0, d=a}, {b=0, d=-a}, the eight labels and the eight rays (i+j)c.
Item 3 is a finite census; the general statement follows from items 1 and 2 by reading the table.
usage: python3 sextic_zeros.py        needs sympy; a few seconds"""
import sympy as sp
from itertools import product
from math import gcd
s, x = sp.symbols('s x')
def P(a, b, c, d):
    p1 = a*d*(a*a - d*d) + b*c*(b*b - c*c); p2 = b*c*(b*b - c*c) - a*d*(a*a - d*d)
    p3 = a**3*(b - c) - a*(b**3 - c**3) + d*(b**3 + c**3) - d**3*(b + c); p4 = a*(b*c + d*d)*(b - c) + d*(b*c - a*a)*(b + c)
    return p1, p2, p3, p4
f = s*x*(s*s - x*x)
AD = {'d=0': (s, 0), 'a=0': (0, s), 'd=a': (s, s), 'd=-a': (s, -s)}
BC = {'c=0': (x, 0), 'b=0': (0, x), 'b=c': (x, x), 'b=-c': (x, -x)}
TAB = {('d=0', 'c=0'): (f, 0), ('d=0', 'b=0'): (-f, 0), ('d=0', 'b=c'): (0, 0), ('d=0', 'b=-c'): (2*f, -2*s*x**3),
       ('a=0', 'c=0'): (-f, 0), ('a=0', 'b=0'): (-f, 0), ('a=0', 'b=c'): (-2*f, 2*s*x**3), ('a=0', 'b=-c'): (0, 0),
       ('d=a', 'c=0'): (0, 0), ('d=a', 'b=0'): (-2*f, -2*s**3*x), ('d=a', 'b=c'): (-2*f, -2*f), ('d=a', 'b=-c'): (2*f, 2*f),
       ('d=-a', 'c=0'): (2*f, 2*s**3*x), ('d=-a', 'b=0'): (0, 0), ('d=-a', 'b=c'): (2*f, 2*f), ('d=-a', 'b=-c'): (2*f, 2*f)}
ok = True
for ka, (a, d) in AD.items():
    for kb, (b, c) in BC.items():
        p1, p2, p3, p4 = [sp.expand(v) for v in P(a, b, c, d)]
        good = p1 == 0 and p2 == 0 and sp.expand(p3 - TAB[ka, kb][0]) == 0 and sp.expand(p4 - TAB[ka, kb][1]) == 0
        if not good: print('MISMATCH', ka, kb, 'p3 =', sp.factor(p3), 'p4 =', sp.factor(p4), '| table', TAB[ka, kb])
        ok &= good
print('table of (p3, p4) as printed:', ok)
a, b, c, d = sp.symbols('a b c d'); p1, p2, _, _ = P(a, b, c, d)
print('p1+p2 =', sp.factor(p1 + p2), '| p1-p2 =', sp.factor(p1 - p2))
# common zeros among integer rays with |coord| <= 6 against the claimed set: four lines, U, eU
def ray(p):
    g = 0
    for v in p: g = gcd(g, abs(v))
    p = tuple(v // g for v in p)
    for v in p:
        if v: return p if v > 0 else tuple(-w for w in p)
def mul(p, q):
    a, b, c, d = p; e, f_, g, h = q
    return (a*e - b*f_ - c*g - d*h, a*f_ + b*e + c*h - d*g, a*g - b*h + c*e + d*f_, a*h + b*g - c*f_ + d*e)
U = [(1, i, j, k) for i in (1, -1) for j in (1, -1) for k in (1, -1)]
claimed = {ray(u) for u in U} | {ray(mul((0, 1, 1, 0), u)) for u in U}
def on_lines(g):
    a, b, c, d = g
    return (b == c and d == 0) or (a == 0 and b == -c) or (c == 0 and d == a) or (b == 0 and d == -a)
R = sorted({ray(p) for p in product(range(-6, 7), repeat=4) if any(p)})
zero = [g for g in R if all(v == 0 for v in P(*g))]
want = [g for g in R if on_lines(g) or g in claimed]
print('integer rays', len(R), '| common zeros', len(zero), '| claimed set', len(want), '| equal:', zero == want)
print('RESULT:', 'as stated' if ok and zero == want else 'FAILED')
