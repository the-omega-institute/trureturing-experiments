"""Second proof of the non-existence part of theorem B (h = sigma(g), all real g at once).
Uses only the twelve quartic equations of section 9.3 (checked in b3_quartic.py).  Not used: the sextic equations, D(g,h), theorem A, the plane certificates.
Step 1  cert190.txt gives polynomials y_k(a,b,c,d) with  sum_k y_k ROW_k = 0 in all eight columns and  y_c2 - 2 y_c3 = m N^3 (p1^2+p2^2+p3^2+p4^2)^2.
        A solution at a real g != 0 therefore forces p1 = p2 = p3 = p4 = 0.
Step 2  the real common zeros of p1..p4 are four lines, the eight rays of U and the eight rays (i+j)U (elementary, 16 lines).
Step 3  on the four lines and at U the twelve equations have no solution.
Arithmetic in step 1: plain Python integers and dictionaries; the polynomial library is only used to print and compare."""
import os, sys, random
from quart190 import *
from t1_lib import ROWS, QUARTICS, PACK, expand, multiply_out
R = Report(); HERE = os.path.dirname(os.path.abspath(__file__)); a, b, c, d = G; N = NN
# ---- p1 .. p4
p1 = a*d*(a*a - d*d) + b*c*(b*b - c*c); p2 = b*c*(b*b - c*c) - a*d*(a*a - d*d)
p3 = a**3*(b - c) - a*(b**3 - c**3) + d*(b**3 + c**3) - d**3*(b + c); p4 = a*(b*c + d*d)*(b - c) + d*(b*c - a*a)*(b + c); assert (p1, p2, p3, p4) == QUARTICS
# ---- the certificate
lines = [l.split() for l in open(os.path.join(HERE, 'cert190.txt')) if l.strip() and l[0] != '#']; assert lines[0][0] == 'mult'; mult = int(lines[0][1]); entries = [(l[0], tuple(int(x) for x in l[1:5]), int(l[5])) for l in lines[1:]]
Y = expand(entries); ns = sum(len(v) for v in Y.values()); okc, t, cnt = multiply_out(Y); T0 = N**3*(p1**2 + p2**2 + p3**2 + p4**2)**2
deg = {k: {(q & 255) + (q >> 8 & 255) + (q >> 16 & 255) + (q >> 24) for q in v} for k, v in Y.items()}
R('step 1: %d orbit coefficients, %d monomials in y_1..y_12, degrees %s, multiplier of %d bits > 0' % (len(entries), ns, {k: sorted(v) for k, v in deg.items()}, mult.bit_length()), mult > 0 and all(len(v) == 1 for v in deg.values()))
R('   the eight columns of sum y_k ROW_k vanish identically (exact, all monomials)', okc, '%d products of integers' % cnt)
R('   y_c2 - 2 y_c3 = m N^3 (p1^2 + p2^2 + p3^2 + p4^2)^2 identically', t == {PACK(m): v*mult for m, v in pdict(T0).items()})
rnd = random.Random(190); oke = True
for _ in range(6):                                                       # another route: numbers only, rows from the numerical table
    g0 = tuple(rnd.randint(-2**60, 2**60) for _ in range(4)); n0 = norm(g0); T_ = table(Mmat(g0), n0); yv = {k: sum(w*g0[0]**(q & 255)*g0[1]**(q >> 8 & 255)*g0[2]**(q >> 16 & 255)*g0[3]**(q >> 24) for q, w in Y[k].items())*(1 if k in ('a1', 'a4') else n0) for k in QORDER}
    oke = oke and all(sum(yv[k]*T_[k].get(cn, 0) for k in QORDER) == 0 for cn in QCOL) and yv['c2'] - 2*yv['c3'] == n0*mult*subst(T0, g0) != 0
R('   the same at six random points with 60-bit coordinates, integers only, rows from the table with numbers put in', oke)
rows4 = dict(zip(QORDER, qpoly())); R('   the rows are those of the table (a1, a4 without the common factor N)', all((ROWS[k].get(cn, PZ)*(N if k in ('a1', 'a4') else 1)) == rows4[k][j] for k in QORDER for j, cn in enumerate(QCOL)))
# ---- step 2
R('step 2: p1 + p2 = 2 bc(b^2-c^2), p1 - p2 = 2 ad(a^2-d^2)', p1 + p2 == 2*b*c*(b*b - c*c) and p1 - p2 == 2*a*d*(a*a - d*d))
s, x = a, b                                                             # parameters: (a,d) = s (al,de), (b,c) = x (be,ga)
at = lambda e, q: e.compose(*[lift(v) for v in q], ctx=CTX); zero, one = PZ, PO
TAB = {}; z = PZ
for nad, (al_, de_) in {'d=0': (1, 0), 'a=0': (0, 1), 'd=a': (1, 1), 'd=-a': (1, -1)}.items():
    for nbc, (be_, ga_) in {'c=0': (1, 0), 'b=0': (0, 1), 'b=c': (1, 1), 'b=-c': (1, -1)}.items(): q = (s*al_, x*be_, x*ga_, s*de_); TAB[nad, nbc] = (at(p3, q), at(p4, q))
f = s*x*(s*s - x*x); g3, g4 = s**3*x, s*x**3
want = {('d=0', 'c=0'): (f, z), ('d=0', 'b=0'): (-f, z), ('d=0', 'b=c'): (z, z), ('d=0', 'b=-c'): (2*(g3 - g4), -2*g4),
        ('a=0', 'c=0'): (-f, z), ('a=0', 'b=0'): (-f, z), ('a=0', 'b=c'): (2*(g4 - g3), 2*g4), ('a=0', 'b=-c'): (z, z),
        ('d=a', 'c=0'): (z, z), ('d=a', 'b=0'): (-2*f, -2*g3), ('d=a', 'b=c'): (-2*f, -2*f), ('d=a', 'b=-c'): (2*f, 2*f),
        ('d=-a', 'c=0'): (2*f, 2*g3), ('d=-a', 'b=0'): (z, z), ('d=-a', 'b=c'): (2*f, 2*f), ('d=-a', 'b=-c'): (2*f, 2*f)}
R('   (p3, p4) on the sixteen lines (a:d), (b:c) in {0, oo, 1, -1}: the table of the review', all(TAB[k] == tuple(lift(v) for v in want[k]) for k in want) and len(TAB) == 16)
# consequence: on each of the 16 lines either p3 = p4 = 0 identically, or the zeros are s = 0, x = 0 and (when both are multiples of s x (s^2-x^2)) s = +-x
L4 = [k for k, v in TAB.items() if v == (0, 0)]; pts = set()
for (nad, nbc), v in TAB.items():
    if (nad, nbc) in L4: continue
    al_, de_ = {'d=0': (1, 0), 'a=0': (0, 1), 'd=a': (1, 1), 'd=-a': (1, -1)}[nad]; be_, ga_ = {'c=0': (1, 0), 'b=0': (0, 1), 'b=c': (1, 1), 'b=-c': (1, -1)}[nbc]
    for s0, x0 in ((1, 0), (0, 1), (1, 1), (1, -1)):
        q = (s0*al_, x0*be_, x0*ga_, s0*de_)
        if subst(p3, q) == 0 == subst(p4, q): pts.add(canon(q))
online = lambda q: (q[1] == q[2] and q[3] == 0) or (q[0] == 0 and q[1] == -q[2]) or (q[2] == 0 and q[3] == q[0]) or (q[1] == 0 and q[3] == -q[0])
Us, EU = {canon(v) for v in U}, {canon(mul(E, v)) for v in U}
R('   common zeros: the four lines %s and the points U, eU' % L4, len(L4) == 4 and {q for q in pts if not online(q)} == Us | EU)
R('   check on all integer rays with |entries| <= 7', all((subst(p1, q) == subst(p2, q) == subst(p3, q) == subst(p4, q) == 0) == (online(q) or q in Us or q in EU) for q in itertools.product(range(-7, 8), repeat=4) if any(q) and math.gcd(*q) == 1 and canon(q) == q))
# ---- step 3
r = {k: [at(e, (s, x, x, z)) for e in rows4[k]] for k in ('c2', 'f1', 'f2', 'e1')}; ix = {cn: i for i, cn in enumerate(QCOL)}; n = s*s + 2*x*x
only = all(e == 0 for k in r for i, e in enumerate(r[k]) if QCOL[i] not in ('Z02', 'Z12', 'al', 'be')) and all(r[k][ix['Z02']] == -r[k][ix['Z12']] and r[k][ix['al']] == r[k][ix['be']] for k in r)
cf = {k: (r[k][ix['Z02']], r[k][ix['al']]) for k in r}
R('step 3: on (s,x,x,0), with X = Z02 - Z12, Y = al + be: 2 s^3 x X = N^2;  2 s x (2 s x Y - N X) = 0;  4 x^2 (x^2 - s^2) Y = 0;  2 s x ((s^2 - 2 x^2) X + s x Y) = 0', only and cf == {'c2': (2*s**3*x, z), 'f1': (-2*s*x*n, 4*s*s*x*x), 'f2': (z, 4*x*x*(x*x - s*s)), 'e1': (2*s*x*(s*s - 2*x*x), 2*s*s*x*x)})
R('   so s x != 0, X != 0, Y != 0, s^2 = x^2 and 3 s^2 = 2 x^2: impossible', 2*(s*s - 2*x*x) + n == 3*s*s - 2*x*x)
MAP = {'s': sigma, 't': lambda q: (q[0], -q[1], -q[2], q[3]), 'r': lambda q: mul(q, I), 'k': lambda q: mul(q, K)}
fam = [lambda u, v: (u, v, v, 0), lambda u, v: (0, v, -v, u), lambda u, v: (u, v, 0, u), lambda u, v: (u, 0, v, -u)]; rk = lambda l: fmpz_mat([list(q) for q in l]).rank(); L0 = [fam[0](1, 0), fam[0](0, 1)]; seen = [L0]; st = [L0]
while st:
    l = st.pop()
    for w in MAP.values():
        l2 = [w(q) for q in l]
        if not any(rk(l2 + m) == 2 for m in seen): seen.append(l2); st.append(l2)
R('   the four lines form one orbit under sigma, tau, rho, kappa (solvability is invariant: b3_quartic.py)', len(seen) == 4 and all(any(rk(l + [h(1, 0), h(0, 1)]) == 2 for l in seen) for h in fam))
R('   no solution at the eight rays of U; solvable at the eight rays of eU', all(not qsolvable(q) for q in Us) and all(qsolvable(q) for q in EU))
# ---- controls
e2 = [(k, m, v + (1 if i == 700 else 0)) for i, (k, m, v) in enumerate(entries)]; ok2, t2, _ = multiply_out(expand(e2)); R('control: one coefficient changed by 1 is refused', not ok2 or t2 != t)
_, t3, _ = multiply_out(Y, {**QRHS, 'c3': -1}); R('control: with right side -1 instead of -2 in c3 the target identity fails', t3 != t)
R.end()
