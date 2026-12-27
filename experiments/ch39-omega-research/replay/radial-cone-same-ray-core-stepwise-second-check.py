#!/usr/bin/env python3
"""Second check for the bound q < 0.04065 on the class G.  Floating point, independent of radial-cone-same-ray-core-stepwise-bound.py.

Random graphs of the class (up to three hidden vertices, several cone edges at every near terminal, edges between two near
terminals, edges with z=0, leaf arms) are expanded by brute force over all open sets and all types of arms.
  A  the expansion reproduces the law of the graph computed by summing over all rays;
  B  the three facts used about the pinned law: positive correlation of A_t and A_u|A_w, the cluster removal inequality;
  C  the eight linear inequalities at states of these graphs and at random collections of up to seven chains, with the true law
     of the state (not with codes) and random arms in the region;
  D  the consequences for the whole graph: P(L) and P(A_c) against the right-hand sides computed from the graph's own tables;
  E  the example of four K edges in a cycle: without pinning the correlation in B is false.
Controls that must fail:  --break=host | unpinned | mult
"""
import itertools, sys, time
import numpy as np

BREAK = next((a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith('--break=')), None)
rng = np.random.default_rng(20261227); t0 = time.time(); allok = True
co = np.arange(12) // 4
Id = np.eye(12); Df = (co[:, None] != co[None, :]).astype(float); Sm = 1 - Id - Df
KK = 2 * Id + Df
lam = Id - Sm / 3; mu = 1.5 * (Id + Sm) - .5
A_, B_, C_ = np.ix_(range(12), range(12), range(12))
three = Sm[A_, B_] * Sm[A_, C_] * Sm[B_, C_]
LAM = [lam[A_, B_] * np.ones((12, 12, 12)), lam[A_, C_] * np.ones((12, 12, 12)), lam[B_, C_] * np.ones((12, 12, 12))]
MUU = [mu[A_, B_] * np.ones((12, 12, 12)), mu[A_, C_] * np.ones((12, 12, 12)), mu[B_, C_] * np.ones((12, 12, 12))]
PAIRS = ((0, 1), (0, 2), (1, 2)); DELTA = 5e-5
cost = 1 / 24 - .085 * sum(LAM) / 3 + 73 / 300 * sum(MUU) / 3 - three


def report(name, ok, info):
    global allok
    allok &= bool(ok); print(('[ok]     ' if ok else '[FAILED] ') + name + '   ' + info, flush=True)


def edge(zero=False):
    """a cone edge x>=y>=z, x+z>=2y"""
    y = 1.; z = 0. if zero else float(rng.choice([0.02, .1, .3, .6, 1.])) * y; x = (2 * y - z) * (1 + float(rng.choice([0, .3, 2, 10])) * rng.random()); return x, y, z


def random_graph():
    h = int(rng.integers(1, 4)); n = 3 + h; te = []; rc = []
    for t in range(3):
        for _ in range(int(rng.integers(1, 3))):
            v = int(rng.integers(0, n))
            while v == t: v = int(rng.integers(0, n))
            te.append((t, v, edge(rng.random() < .3)))
    for u, v in itertools.combinations(range(3, n), 2):
        if rng.random() < .8: rc.append((u, v, float(10 ** rng.uniform(-.5, 2.5))))
    while len(te) * 2 + len(rc) > 12: te.pop(int(rng.integers(len(te))))
    return n, te, rc


def law_direct(n, te, rc):
    letters = 'abcdefgh'; ops = []; sub = []
    for t, v, (x, y, z) in te: ops.append(x * Id + y * Df + z * Sm); sub.append(letters[t] + letters[v])
    for u, v, w in rc: ops.append(1 + w * Id); sub.append(letters[u] + letters[v])
    for i in range(n): ops.append(np.ones(12)); sub.append(letters[i])
    return np.einsum(','.join(sub) + '->abc', *ops, optimize='greedy')


def expand(n, te, rc):
    """hosts: K edges (terminal, vertex) and same-ray edges (u,v,weight)"""
    N = n; Kd = []; R = list(rc); const = 1.
    for t, v, (x, y, z) in te:
        if z == 0:
            Kd.append((t, v)); const *= y; al = x / (2 * y) - 1
            if al > 0: R.append((t, v, al))
        else:
            al, be = x / (2 * y - z) - 1, y / z - 1; const *= z
            if al > 0: R.append((t, v, al))
            if be > 0: Kd.append((t, N)); R.append((N, v, (1. if BREAK == 'host' else 10.) * be)); const /= 10; N += 1
    return N, Kd, R, const


def states(n, te, rc):
    """list of (coefficient, kinds, law) over all open sets and all types"""
    N, Kd, R, const = expand(n, te, rc); out = {}
    kern = {}
    for v in itertools.product(range(3), repeat=3):
        arm = [np.ones((12, 12)), KK, Id]; kern[v] = np.einsum('sa,sb,sc->abc', arm[v[0]], arm[v[1]], arm[v[2]])
    for bits in itertools.product((0, 1), repeat=len(R)):
        par = list(range(N))
        def find(x):
            while par[x] != x: x = par[x]
            return x
        w = const
        for b, (u, v, z) in zip(bits, R):
            if b:
                w *= z; x, y = find(u), find(v)
                if x != y: par[max(x, y)] = min(x, y)
        cl = {}
        for i in range(N): cl.setdefault(find(i), []).append(i)
        lists = []
        for X in cl.values():
            inside = [t in X for t in range(3)]; num = [sum(1 for t, v in Kd if t == s and v in X) for s in range(3)]; arms = []
            for s in range(3):
                if inside[s]: arms.append([(2, 2. ** num[s])])
                elif num[s]: arms.append([(1, 1.)] + ([(2, 2. ** num[s] - 2)] if num[s] > 1 else []))
                else: arms.append([(0, 1.)])
            opts = []
            for a in itertools.product(*arms):
                v = tuple(z[0] for z in a); c = a[0][1] * a[1][1] * a[2][1]
                if sum(z > 0 for z in v) < 2: opts.append((c * kern[v][0, 0, 0], None))          # constant factor
                else: opts.append((c, v))
            lists.append(opts)
        for ch in itertools.product(*lists):
            c = w; kinds = []
            for a, v in ch:
                c *= a
                if v is not None: kinds.append(v)
            k = tuple(sorted(kinds)); out[k] = out.get(k, 0.) + c
    res = []
    for k, c in out.items():
        L = np.ones((12, 12, 12))
        for v in k: L = L * kern[v]
        res.append((c, k, L))
    return res


def flags(kinds):
    star = np.zeros(3); link = np.zeros(3); n = 0
    for v in kinds:
        n += max(v) == 2
        for t in range(3):
            if v[t] == 2 and min(v) >= 1: star[t] = 1
        T = [t for t in range(3) if v[t]]
        if len(T) == 2 and sorted(v[t] for t in T) == [1, 2]: link[PAIRS.index(tuple(T))] += 1
    return star, link, n


Jm = np.full((12, 12), 1 / 12); Km = KK / 10


def pull(f, arms):
    B = [i * Id + j * Jm + k * Km for i, j, k in arms]
    return np.einsum('ax,by,cz,xyz->abc', B[0], B[1], B[2], f, optimize='greedy')


STEP = [  # name, region, constant, sign of the event, e, T(4), l, removal(2), x, fkg(2), smallest value found by the exact program
    ('arms 1', ((0, 1), (0, 1), (.95, 1)), 0, None, 1, (.040702, -.033509, -.051813, .065380), None, None, None, None, 2.558e-3),
    ('arms 2', ((0, .95), (0, .95), (.8, .95)), 0, None, 1, (-.041023, .017221, -.013683, .017355), None, None, None, None, 5.051e-3),
    ('arms 3', ((0, .8), (0, .8), (.06, .8)), 0, None, 1, (.056938, -.027654, .038861, -.025921), None, None, None, None, 2.524e-2),
    ('P(L)<=0.49', ((0, .06),) * 3, .49, 'L', .288775, (.004005, .004005, -.007078, -.007078), None, None, None, None, 1.406e-3),
    ('P(A)>=0.083', ((0, .06),) * 3, -.083, 'A', .262353, (.004627, -.003599, -.004252, .004198), .49, (0, .980392), None, None, 3.445e-4),
    ('P(L)<=0.315', ((0, .06),) * 3, .315, 'L', .625654, (.002330, .002330, -.004305, -.004305), .49, (1.147189, 1.147189), .083, (.111522, .111522), 8.768e-4),
    ('P(A)>=0.1053', ((0, .06),) * 3, -.1053, 'A', .151681, (.004738, -.003846, -.003010, .003978), .315, (0, .733832), .083, (.032224, 1.055), 2.400e-4),
    ('final', ((0, .06),) * 3, 0, None, 1, (-.000558, -.000558, .000559, .000559), .315, (.622466, .622466), .1053, (.637099, .637099), 1.993e-4)]
if BREAK == 'mult': STEP[-1] = STEP[-1][:9] + ((.2, .2),) + STEP[-1][10:]


def value(s, star, link, n, L, arms):
    """left side of one inequality at one state; L normalised to 1 at equal rays"""
    name, reg, const, ev, e, T, l, rem, x, fkg, low = s
    f = e * (cost - DELTA) + T[0] * (LAM[0] - .04) + T[1] * (LAM[1] + LAM[2] - .08) + T[2] * (MUU[0] - .01) + T[3] * (MUU[1] + MUU[2] - .02)
    v = const + float((pull(f, arms) * L).sum())
    if ev == 'L': v -= n > 0
    if ev == 'A': v += star[2]
    if l is not None:
        for p in range(3): v += (rem[0] if p == 0 else rem[1]) * link[p] * ((1 - l) if n > 1 else -l)
    if x is not None:
        for t in range(3):
            b = max(star[(t + 1) % 3], star[(t + 2) % 3]); v -= (fkg[1] if t == 2 else fkg[0]) * (star[t] * b - x * b)
    return v


def random_arm(lo, hi):
    e = lo + (hi - lo) * float(rng.choice([0, rng.random(), 1])); u = float(rng.choice([0, rng.random(), 1])); return 1 - e, e * u, e * (1 - u)


# ------------------------------------------------------------------------------------------------ run
dev = 0.; fk = rm = 9.; low = {s[0]: 9. for s in STEP}; cons = 9.; ng = nst = 0
while time.time() - t0 < 170 and ng < 1500:
    n, te, rc = random_graph(); D = law_direct(n, te, rc); st = states(n, te, rc); ng += 1; S = sum(c * L for c, k, L in st); dev = max(dev, np.abs(S - D).max() / D.max())
    val = np.array([c * (L.sum() if BREAK == 'unpinned' else L[0, 0, 0]) for c, k, L in st]); P = val / val.sum(); F = [flags(k) for c, k, L in st]; star = np.array([f[0] for f in F]); link = np.array([f[1] for f in F]); num = np.array([f[2] for f in F]); nst += len(st)
    pl = P[num > 0].sum()
    for t in range(3):
        b = np.maximum(star[:, (t + 1) % 3], star[:, (t + 2) % 3]); fk = min(fk, (P * star[:, t] * b).sum() - (P * star[:, t]).sum() * (P * b).sum())
        rm = min(rm, pl * (P * link[:, t] * (num == 1)).sum() - (1 - pl) * (P * link[:, t] * (num > 1)).sum())
    sel = rng.choice(len(st), size=min(12, len(st)), replace=False)
    for s in STEP:
        arms = [random_arm(*r) for r in s[1]]
        for i in sel:
            L = st[i][2] / st[i][2][0, 0, 0]; low[s[0]] = min(low[s[0]], value(s, star[i], np.minimum(link[i], 1), num[i], L, arms))
    # consequences for the whole graph, with its own P(L), P(A) in place of the numbers 0.49, 0.083, ...
    psi = np.array([c * L[0, 0, 0] for c, k, L in st]).sum()
    for s in STEP[3:7]:
        arms = [random_arm(*r) for r in s[1]]; tot = sum(c * L[0, 0, 0] / psi * value(s, star[i], np.minimum(link[i], 1), num[i], L / L[0, 0, 0], arms) for i, (c, k, L) in enumerate(st)); cons = min(cons, tot)
# random collections of up to seven chains, not tied to a graph
kd = [v for v in itertools.product(range(3), repeat=3) if sum(x > 0 for x in v) >= 2]; kern_ = {}
for v in kd:
    arm = [np.ones((12, 12)), KK, Id]; kern_[v] = np.einsum('sa,sb,sc->abc', arm[v[0]], arm[v[1]], arm[v[2]]); kern_[v] = kern_[v] / kern_[v][0, 0, 0]
for _ in range(2500):
    ks = [kd[int(rng.integers(20))] if rng.random() < .5 else [(1, 1, 1), (1, 1, 0), (2, 1, 1), (1, 1, 2), (2, 1, 0), (0, 1, 2)][int(rng.integers(6))] for _ in range(int(rng.integers(1, 8)))]
    L = np.ones((12, 12, 12))
    for v in ks: L = L * kern_[v]
    f = flags(ks)
    for s in STEP: low[s[0]] = min(low[s[0]], value(s, f[0], np.minimum(f[1], 1), f[2], L, [random_arm(*r) for r in s[1]]))
report('A  expansion against direct summation', dev < 1e-9, '%d graphs, %d states, largest relative deviation %.1e' % (ng, nst, dev))
report('B  correlation of A_t with A_u|A_w', fk > -1e-12, 'smallest value %.2e' % fk)
report('B  cluster removal', rm > -1e-12, 'smallest value %.2e' % rm)
for s in STEP: report('C  ' + s[0], low[s[0]] >= s[10] * .999, 'smallest value %.3e, exact program %.3e' % (low[s[0]], s[10]))
report('D  averages over whole graphs', cons > 0, 'smallest value %.3e' % cons)


def cycle():
    """terminal pairs replaced by hidden vertices: four K edges in a cycle 1-2-3-4; correlation of {1=3} and {2=4} in the K weighted law and in the law with 2, 4 as hosts of a pinned vertex"""
    T = np.einsum('ab,bc,cd,da->abcd', KK, KK, KK, KK); Z = T.sum(); e13 = np.einsum('abad->', T) / Z; e24 = np.einsum('abcb->', T) / Z; both = np.einsum('abab->', T) / Z
    return both - e13 * e24


x = cycle(); report('E  four K edges in a cycle: correlation without pinning is negative', x < 0, '%.4f' % x)
print('%.0f s' % (time.time() - t0)); print('RESULT: ' + ('as stated' if allok else 'FAILED')); sys.exit(0 if allok else 1)
