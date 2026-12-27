# Main-line independent check (three added rational labels and the Haar sixth moments).
# No code shared with the other programs.  Exact parts: Fraction / python-flint.  Sampling parts: scipy linprog (floating point).
import itertools, math, random
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from flint import fmpq, fmpq_mat

ok_all = True
def check(name, cond, extra=""):
    global ok_all
    ok_all &= bool(cond)
    print(("[ok]   " if cond else "[FAIL] ") + name + ((" -- " + extra) if extra else ""))

def qmul(a, b):
    return (a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0])
def qconj(a): return (a[0], -a[1], -a[2], -a[3])
def qnorm(a): return sum(x*x for x in a)

MON = [e for e in itertools.product(range(7), repeat=4) if sum(e) == 6]
assert len(MON) == 84
def mono_vec(q):
    """the 84 monomials on the unit vector q/|q|; exact when q is rational and |q|^2 is a rational square -- here we only need |q|^6 = (|q|^2)^3"""
    n3 = qnorm(q) ** 3
    return [q[0]**e[0] * q[1]**e[1] * q[2]**e[2] * q[3]**e[3] / n3 for e in MON]

# ---- Haar moments on S^3: Gamma formula, and the average over the 24 octahedral rays ----
def dfact(n):  # (2n-1)!!
    r = 1
    for k in range(1, 2*n, 2): r *= k
    return r
def haar(e):
    if any(x % 2 for x in e): return F(0)
    # E[prod x_i^{2a_i}] on S^3 = prod (2a_i-1)!! / (4*6*8...) with n = 4: denominator n(n+2)...(n+2m-2), m = 3
    num = 1
    for x in e: num *= dfact(x // 2)
    return F(num, 4 * 6 * 8)
HAAR = [haar(e) for e in MON]
T12 = [(1,0,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1)] + [(1,s,t,u) for s in (1,-1) for t in (1,-1) for u in (1,-1)]
OLD = T12[4:]
OT12 = [tuple(v) for v in set(tuple(sorted_sign) for sorted_sign in
        [min(p, tuple(-x for x in p)) for p in
         [tuple(s if k == a else (t if k == b else 0) for k in range(4)) for a in range(4) for b in range(a+1, 4) for s in (1,) for t in (1,-1)]])]
assert len(OT12) == 12
O24 = T12 + OT12
avg = [sum(F(1) * v for v in col) / 24 for col in zip(*[mono_vec(tuple(F(x) for x in o)) for o in O24])]
check("Haar sixth moments (Gamma formula) equal the average over the 24 octahedral rays, all 84 monomials", avg == HAAR,
      "E[w^6] = %s, E[w^4 x^2] = %s, E[w^2 x^2 y^2] = %s" % (haar((6,0,0,0)), haar((4,2,0,0)), haar((2,2,2,0))))
avgT = [sum(F(1) * v for v in col) / 12 for col in zip(*[mono_vec(tuple(F(x) for x in o)) for o in T12])]
check("control: the 12 Hurwitz rays alone do not give the sixth moments", avgT != HAAR)

# ---- the linear system for a set of added labels ----
def pair_columns(labels, exact):
    L = OLD + list(labels)
    cols = []; names = []
    for a in range(len(L)):
        for b in range(a, len(L)):
            x = qmul(L[a], qconj(L[b])); y = qmul(L[b], qconj(L[a]))
            if exact:
                vx = mono_vec(tuple(F(t) for t in x)); vy = mono_vec(tuple(F(t) for t in y))
                cols.append([(p + q) / 2 for p, q in zip(vx, vy)])
            else:
                vx = np.array(mono_vec(tuple(float(t) for t in x))); vy = np.array(mono_vec(tuple(float(t) for t in y)))
                cols.append((vx + vy) / 2)
            names.append((a, b))
    return cols, names

def lp_feasible(labels):
    cols, names = pair_columns(labels, False)
    A = np.array(cols).T; b = np.array([float(h) for h in HAAR])
    res = linprog(np.zeros(A.shape[1]), A_eq=A, b_eq=b, bounds=[(0, None)] * A.shape[1], method="highs")
    return res.status == 0

def signed_law_exists(labels):
    cols, names = pair_columns(labels, True)
    n = len(cols)
    M = fmpq_mat(84, n, [fmpq(cols[j][i].numerator, cols[j][i].denominator) for i in range(84) for j in range(n)])
    Mb = fmpq_mat(84, n + 1, [(fmpq(cols[j][i].numerator, cols[j][i].denominator) if j < n else fmpq(HAAR[i].numerator, HAAR[i].denominator)) for i in range(84) for j in range(n + 1)])
    return M.rank() == Mb.rank()

g = (4, 3, 0, 0); gi = (4, -3, 0, 0); h = (1, 1, 1, 1)
gh = qmul(g, h); gih = qmul(gi, h)
four = [g, gh, gi, gih]
check("control: the four labels g, gh, g^-1, g^-1 h have a signed law (exact rank) and a nonnegative law (LP)", signed_law_exists(four) and lp_feasible(four))
drop = [signed_law_exists([four[j] for j in range(4) if j != i]) for i in range(4)]
check("the four labels with any one removed: no law at all, signed or not (exact rank)", not any(drop))
octa = [(1, 1, 0, 0), gh, gih]
check("the labels 1+i, gh, g^-1 h carry a nonnegative law (LP) -- the octahedral direction 1+i has norm 2, not a rational unit", lp_feasible(octa) and signed_law_exists(octa))

# ---- the permanent ----
def rot(q):
    w, x, y, z = q; n = qnorm(q)
    return [[(w*w+x*x-y*y-z*z)/n, 2*(x*y-w*z)/n, 2*(x*z+w*y)/n],
            [2*(x*y+w*z)/n, (w*w-x*x+y*y-z*z)/n, 2*(y*z-w*x)/n],
            [2*(x*z-w*y)/n, 2*(y*z+w*x)/n, (w*w-x*x-y*y+z*z)/n]]
def per(q):
    R = rot(q)
    return sum(R[0][s[0]] * R[1][s[1]] * R[2][s[2]] for s in itertools.permutations(range(3)))
Fq = lambda q: tuple(F(x) for x in q)
check("per = 1 on the 12 Hurwitz rays and -1 on the other 12 octahedral rays", all(per(Fq(o)) == 1 for o in T12) and all(per(Fq(o)) == -1 for o in OT12))
check("per(gh) = per(g^-1 h) = -527/625 and per((143+24i)/145) = 347821633/442050625",
      per(Fq(gh)) == F(-527, 625) and per(Fq(gih)) == F(-527, 625) and per(Fq((143, 24, 0, 0))) == F(347821633, 442050625))
rnd = random.Random(1)
bad = 0
for _ in range(300):
    q = tuple(F(rnd.randint(-9, 9)) for _ in range(4))
    if qnorm(q) == 0: continue
    for t in T12[:6]:
        if per(qmul(q, Fq(t))) != per(q) or per(qmul(Fq(t), q)) != per(q): bad += 1
check("per is invariant under left and right multiplication by Hurwitz rays (300 random rational q, 6 rays)", bad == 0)
# per is a sextic form on S^3 with Haar mean 0: integrate numerically by its expansion -- check via the 24-ray average of per plus harmonicity sample
check("mean of per over the 24 octahedral rays is 0 (the rays integrate sextic forms exactly)", sum(per(Fq(o)) for o in O24) == 0)
thr = math.sqrt(6) / 2 - 1
roots = [(-9 + math.sqrt(89)) / 4, thr, (-14 + math.sqrt(304)) / 18]
check("thresholds of the three cases: 0.1085, 0.2247, 0.1909; the largest is sqrt(6)/2 - 1", abs(roots[0] - 0.1085) < 1e-4 and abs(roots[2] - 0.1909) < 1e-4 and max(roots) == thr, "%.6f %.6f %.6f" % tuple(roots))

# ---- sampling Theorem 1: labels on the 18 circles ----
E = [(0,1,0,0), (0,0,1,0), (0,0,0,1)]
def circle_label():
    while True:
        u, v = rnd.randint(-12, 12), rnd.randint(-12, 12)
        if (u, v) == (0, 0) or math.gcd(u, v) != 1: continue
        if abs(u) == abs(v) or u == 0 or v == 0: continue        # keep off the octahedral rays and off T
        e = rnd.choice(E); t = rnd.choice(T12)
        return qmul(tuple(u * (1 if k == 0 else 0) + v * e[k] for k in range(4)), t)
feas = 0; N1 = 400
for _ in range(N1):
    if lp_feasible([circle_label(), circle_label(), circle_label()]): feas += 1
check("Theorem 1, sampling: %d random triples of labels on the 18 circles, none has a nonnegative law (LP)" % N1, feas == 0, "feasible: %d" % feas)
# coaxial family: same left axis, the three right cosets; signed law exists, nonnegative does not
def coax(u, v, e, k): return qmul((u, v, 0, 0), [(1,0,0,0), h, qmul(h, h)][k])
tri = [coax(4, 3, 0, 0), coax(12, 5, 0, 1), coax(15, 8, 0, 2)]
check("a coaxial triple (4+3i)/5, (12+5i)/13 h, (15+8i)/17 h^2: signed law exists (exact rank), no nonnegative law (LP)", signed_law_exists(tri) and not lp_feasible(tri))
tri2 = [(4, 3, 0, 0), (12, 0, 5, 0), (15, 0, 0, 8)]
check("the three-axis triple (4+3i)/5, (12+5j)/13, (15+8k)/17: signed law exists (exact rank), no nonnegative law (LP)", signed_law_exists(tri2) and not lp_feasible(tri2))

# ---- sampling Theorem 2: labels with per > sqrt(6)/2 - 1 ----
feas = 0; N2 = 300; cnt = 0; minper = 1.0
while cnt < N2:
    labs = []
    for _ in range(3):
        r = [rnd.uniform(-0.75, 0.75) for _ in range(3)]
        labs.append(qmul((1.0, r[0], r[1], r[2]), tuple(float(x) for x in rnd.choice(T12))))
    ps = [per(q) for q in labs]
    if min(ps) <= thr + 1e-3: continue
    cnt += 1; minper = min(minper, min(ps))
    if lp_feasible(labs): feas += 1
check("Theorem 2, sampling: %d random triples of real labels with all three per > 0.2257, none has a nonnegative law (LP)" % N2, feas == 0, "feasible: %d, smallest per in the sample %.4f" % (feas, minper))

# ---- exact rank test on random rational unit triples with small odd denominators ----
def unit_rays(nmax):
    out = set()
    R = range(-nmax, nmax + 1)
    for n in range(3, nmax + 1, 2):
        for a in range(0, n + 1):
            for b in R:
                for c in R:
                    d2 = n*n - a*a - b*b - c*c
                    if d2 < 0: continue
                    d = math.isqrt(d2)
                    if d*d != d2: continue
                    for dd in {d, -d}:
                        q = (a, b, c, dd)
                        if math.gcd(math.gcd(a, b), math.gcd(c, dd)) != 1: continue
                        if sum(1 for x in q if x) == 1: continue
                        out.add(min(q, tuple(-x for x in q)))
    return sorted(out)
rays = unit_rays(9)
print("   integer rays with odd norm n = 3, 5, 7, 9 (excluding the coordinate rays): %d" % len(rays))
def left_axis_class(q):
    """returns the set of pairs (left axis n, coset) for which q is on one of the 18 circles; empty if on none"""
    res = []
    for n in range(3):
        for t in T12:
            x = qmul(q, qconj(t))           # q = (u + v e_n) t  <=>  q t^-1 in span(1, e_n)
            if all(x[1 + m] == 0 for m in range(3) if m != n): res.append(n)
    return set(res)
laws = 0; NR = 150; nonaxis_laws = 0
for _ in range(NR):
    tr = rnd.sample(rays, 3)
    if signed_law_exists(tr):
        laws += 1
        if not all(left_axis_class(q) for q in tr): nonaxis_laws += 1
check("%d random triples of rational unit labels with odd denominators up to 9 (exact rank): a signed law occurs only for triples on the 18 circles" % NR, nonaxis_laws == 0,
      "triples with a signed law in the sample: %d" % laws)

print("RESULT: " + ("as stated" if ok_all else "FAILED"))
