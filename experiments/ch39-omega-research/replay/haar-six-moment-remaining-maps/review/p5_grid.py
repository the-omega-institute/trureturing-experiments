"""Second reading, part B, second route: the same identities on a unisolvent integer grid, numbers only, no expansion of orbit sums.
usage: python3 p5_grid.py NAME DIR
The orbit sum of a line (alpha, beta, c) is written as an average over the group,
    c * |orbit| / |Gamma| * sum over (A, B) in Gamma of (A g)^alpha (B q)^beta,
and evaluated with Python integers (common denominator |Gamma|).
Why the points suffice: for one address class q(g) the substituted form P(g) = F_g(q(g)) is homogeneous of degree
D = deg_g(F) + 6 * (degree of the address in g).  P(1, x, y, z) has total degree <= D in three variables.  A polynomial of total
degree <= D that vanishes at all integer points x, y, z >= 0, x + y + z <= D is zero (induction: on z = 0 it is zero by the
two-variable case, so z divides it; divide and shift).  P = 0 follows because P is homogeneous."""
import sys, time
from q195 import mul, conj, norm, U, V, Tset, ONE, I, J, K, read_cert, gamma_group, map_lin, lin_apply, mono_pull, haar192

name, folder = sys.argv[1], sys.argv[2]
MAPS = {'id': (ONE, ONE), 'A1': ((1, 1, 0, 0), ONE), 'A2': ((1, 1, 0, 0), J), 'B': ((0, 1, 1, 0), I), 'C3': ((1, 1, 1, 1), ONE),
        'I1': (K, ONE), 'I2': (I, K), 'I3': (K, K), 'I4': ((0, 1, 1, 0), ONE), 'I5': (ONE, K)}
o, v = MAPS[name]
C, k, rows = read_cert(f'{folder}/cert_{name}.txt')
Gam = gamma_group(map_lin(o, v))
t0 = time.time()
ok = True


def check(label, cond, extra=''):
    global ok
    ok &= bool(cond)
    print('ok  ' if cond else 'FAIL', label, extra, flush=True)


# weight |orbit| of each line, and lines grouped by the q-exponent
by_beta = {}
for al, be, c in rows:
    keys = set()
    for A, B in Gam:
        keys.add((mono_pull(A, al)[1], mono_pull(B, be)[1]))
    by_beta.setdefault(be, []).append((al, c*len(keys)))
betas = sorted(by_beta)
dg = sum(rows[0][0])


def gvalues(g):
    """for every (A, B) in Gamma the list of  sum c |orbit| (A g)^alpha  over the lines with q-exponent beta"""
    out = []
    P = [[1]*(dg + 1) for _ in range(4)]
    for j in range(4):
        for e in range(1, dg + 1):
            P[j][e] = P[j][e - 1]*g[j]
    for A, B in Gam:
        img, sgn = A
        # (A g)_{img[j]} = sgn[j] g_j, so (A g)^alpha = prod_j (sgn[j] g_j)^alpha[img[j]]
        T = []
        for j in range(4):
            T.append(P[j] if sgn[j] > 0 else [x if e % 2 == 0 else -x for e, x in enumerate(P[j])])
        t0_, t1_, t2_, t3_ = T
        i0, i1, i2, i3 = img
        col = []
        for be in betas:
            s = 0
            for al, c in by_beta[be]:
                s += c*t0_[al[i0]]*t1_[al[i1]]*t2_[al[i2]]*t3_[al[i3]]
            col.append(s)
        out.append((B, col))
    return out


def value(gv, q):
    """|Gamma| * F_g(q)"""
    tot = 0
    P = [[1, x, x**2, x**3, x**4, x**5, x**6] for x in q]
    for (img, sgn), col in gv:
        i0, i1, i2, i3 = img
        for be, c in zip(betas, col):
            if c:
                e0, e1, e2, e3 = be[i0], be[i1], be[i2], be[i3]
                m = P[0][e0]*P[1][e1]*P[2][e2]*P[3][e3]
                neg = (e0 if sgn[0] < 0 else 0) + (e1 if sgn[1] < 0 else 0) + (e2 if sgn[2] < 0 else 0) + (e3 if sgn[3] < 0 else 0)
                tot += -c*m if neg % 2 else c*m
    return tot


def gam_num(g):
    return tuple(mul(mul(mul(o, g), conj(o)), v))   # not divided by |o|^2: only a positive factor of the address


def target(g):
    if name == 'id':
        return C*norm(g)**2
    s = 0
    for r in range(4):
        for t in range(r + 1, 4):
            u, w = [x for x in range(4) if x not in (r, t)]
            s += (g[r]*g[t]*(g[r]**2 - g[t]**2))**2 + 3*(g[r]*g[t]*(g[u]**2 - g[w]**2))**2
    return C*norm(g)**k*s


two = name != 'id'
Dlin, Dquad = dg + 6, dg + 12
Dmax = Dquad if two else Dlin
pts = [(1, x, y, z) for x in range(Dmax + 1) for y in range(Dmax + 1 - x) for z in range(Dmax + 1 - x - y)]
print(f'{name}: |Gamma| = {len(Gam)}, degree in g {dg}, grid for degree {Dmax}: {len(pts)} points', flush=True)
n = {'hurwitz': 0, 'linear': 0, 'quadratic': 0, 'mean': 0}
bad = {'hurwitz': 0, 'linear': 0, 'quadratic': 0, 'mean': 0}
ctl_shift = 0
for g in pts:
    s = g[1] + g[2] + g[3]
    gv = gvalues(g)
    h = gam_num(g)
    if s <= dg:
        for t in Tset:
            n['hurwitz'] += 1
            bad['hurwitz'] += value(gv, t) != 0
        m = sum(c*haar192(be) for _, col in gv for be, c in zip(betas, col))
        n['mean'] += 1
        bad['mean'] += m != len(Gam)*target(g)
    if s <= Dlin:
        for x in ((g, h) if two else (g,)):
            for c in U:
                n['linear'] += 2
                bad['linear'] += (value(gv, mul(x, conj(c))) != 0) + (value(gv, mul(c, conj(x))) != 0)
    if two:
        n['quadratic'] += 2
        bad['quadratic'] += (value(gv, mul(g, conj(h))) != 0) + (value(gv, mul(h, conj(g))) != 0)
    if s <= 3:
        ctl_shift += value(gv, mul(g, (1, 1, 0, 0))) != 0
print('evaluations', n, '| not as claimed', bad)
check('F_g is zero on all address classes (grid argument, exact integers)', bad['hurwitz'] == bad['linear'] == bad['quadratic'] == 0)
check('192 mean F_g = C N^k (S1 + 3 S2)' if two else '192 mean F_g = C N^2', bad['mean'] == 0)
check('control: at g(1+i), which is not an address, the form is not always zero', ctl_shift > 0, ctl_shift)
print('secs', int(time.time() - t0))
print('RESULT:', 'as stated' if ok else 'FAILED')
sys.exit(0 if ok else 1)
