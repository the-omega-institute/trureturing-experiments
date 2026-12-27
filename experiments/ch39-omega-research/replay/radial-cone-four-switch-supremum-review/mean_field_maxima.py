#!/usr/bin/env python3
"""Second reader, part 11: Lemma B of radial-cone-switch-family.md, the one numerical fact behind "values as close to q_s as desired".

Statement: phi(x) = -sum x_i ln x_i + (beta/2) sum x_i^2 on the simplex with 12 coordinates, beta = (11/5) ln 11, has exactly 13 maxima:
u = (1/12,...,1/12) and the twelve points o_r with one coordinate 11/12 and the others 1/132.
Proof without interval arithmetic (the steps marked [ok] are the finite facts used):
 1. The slope of -x ln x at 0 is infinite, so a maximum lies inside the simplex.  There beta x_i - ln x_i is the same for all i.  t -> beta t - ln t falls
    on (0,1/beta) and rises after it, so the x_i take at most two values, one of them > 1/beta.  Two coordinates with the value l > 1/beta: along
    e_i - e_j the second derivative is 2(beta - 1/l) > 0, not a maximum.  So a maximum is u or, up to order, x(m) = ((1+11m)/12, (1-m)/12, ...), 0 < m < 1.
 2. d/dm phi(x(m)) = (11/12) k(m),  k(m) = beta m - ln(1+11m) + ln(1-m).
 3. k(10/11 - m) = -k(m).  So k(0) = k(5/11) = k(10/11) = 0 and phi(x(10/11)) = phi(u).
 4. k'(m) = beta - 11/(1+11m) - 1/(1-m) rises on (0,5/11) and falls on (5/11,1).  k'(0) = beta - 12 < 0, k'(5/11) = beta - 11/3 > 0, k'(10/11) = beta - 12 < 0.
    So k' has exactly two zeros on (0,1), hence k has at most three zeros on [0,1): 0, 5/11, 10/11, and k < 0 on (0,5/11), k > 0 on (5/11,10/11), k < 0 after 10/11.
    phi(x(m)) falls, rises back to phi(u) at m = 10/11, and falls again.  Maxima: m = 0 and m = 10/11.
Last line: RESULT: as stated / RESULT: FAILED
"""
import sys
import sympy as sp
OK = True
def check(name, cond, info=''):
    global OK; OK = OK and bool(cond); print(('[ok]   ' if cond else '[FAIL] ') + name + ('   ' + info if info else ''), flush=True)
m, b = sp.symbols('m beta', real=True); l11 = sp.log(11); beta = sp.Rational(11, 5) * l11
x1, x0 = (1 + 11 * m) / 12, (1 - m) / 12; phi = -x1 * sp.log(x1) - 11 * x0 * sp.log(x0) + b / 2 * (x1 ** 2 + 11 * x0 ** 2); k = b * m - sp.log(1 + 11 * m) + sp.log(1 - m)
d = sp.diff(phi, m) - sp.Rational(11, 12) * k
check('2. derivative along x(m): the difference is constant in m and vanishes at m = 0', sp.simplify(sp.diff(d, m)) == 0 and sp.simplify(sp.expand_log(d.subs(m, 0), force=True)) == 0)
s = k.subs(b, beta); t = s.subs(m, sp.Rational(10, 11) - m) + s
check('3. k(10/11-m) + k(m): derivative zero, value zero at m = 0', sp.simplify(sp.diff(t, m)) == 0 and sp.simplify(sp.expand_log(t.subs(m, 0), force=True)) == 0)
check('3. k(0) = k(5/11) = k(10/11) = 0', all(sp.simplify(sp.expand_log(s.subs(m, v), force=True)) == 0 for v in (0, sp.Rational(5, 11), sp.Rational(10, 11))))
k2 = sp.together(sp.diff(k, m, 2)); num = sp.factor(sp.numer(k2)); zeros = sp.solve(num, m)
check("4. k'' has the single zero 5/11 on (0,1), positive before and negative after", [z for z in zeros if 0 < z < 1] == [sp.Rational(5, 11)] and k2.subs(m, 0) > 0 and k2.subs(m, sp.Rational(9, 10)) < 0, 'numerator %s' % num)
k1 = sp.diff(k, m); check("4. k'(0) = k'(10/11) = beta - 12, k'(5/11) = beta - 11/3", [sp.simplify(k1.subs(m, v) - b) for v in (0, sp.Rational(10, 11), sp.Rational(5, 11))] == [-12, -12, -sp.Rational(11, 3)])
# 11/3 < beta < 12  is  11^3 > e^5  and  11 < e^(60/11);  rational bounds  2.718 < e < 2.719
check('4. 11/3 < (11/5) ln 11 < 12', sp.Rational(2719, 1000) ** 5 < 11 ** 3 and sp.Rational(2718, 1000) ** 60 > 11 ** 11)
check('x(10/11) = (11/12, 1/132, ...)', x1.subs(m, sp.Rational(10, 11)) == sp.Rational(11, 12) and x0.subs(m, sp.Rational(10, 11)) == sp.Rational(1, 132))
print('RESULT: ' + ('as stated' if OK else 'FAILED')); sys.exit(0 if OK else 1)
