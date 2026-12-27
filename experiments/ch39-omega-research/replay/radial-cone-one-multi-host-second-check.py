#!/usr/bin/env python3
"""Second check for "one terminal with any number of y>z edges": floating point, no code shared with radial-cone-one-multi-host-certificate.py.

Random graphs: terminals a,b,c, host y of b, host z of c, one to three hosts x_i of a, at most one further hidden vertex,
random edges 1+wI.  Everything is computed by brute force over the open sets (and over the ghost edges a-x_i).
  A  the law of a,b,c summed over all rays equals the sum over the patterns, with weights read off the open sets;
  B  for every inequality of radial-cone-one-multi-host-certificate.json and its mirror image: the sign holds in the comparison measure of the
     graph, and the four probabilities computed on the graph equal those computed from the pattern weights;
  C  all coefficients of the certificate are positive (own code, double precision), and the identity
        l(w)(qbar-q) + tables - correlations = positive form        holds with the numbers of the graphs.
Controls that must fail:  --break=kappa (wrong cluster weight) | ineq (one inequality reversed) | cert (one multiplier halved)
Last line: RESULT: as stated / RESULT: FAILED
"""
import itertools, json, os, sys, time
import numpy as np

BREAK = next((a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith('--break=')), None)
HERE = os.path.dirname(os.path.abspath(__file__)); D = json.load(open(os.path.join(HERE, 'radial-cone-one-multi-host-certificate.json')))
rng = np.random.default_rng(174); t0 = time.time(); allok = True; QBAR = float(D['bound'])


def report(name, ok, info=''):
    global allok
    allok &= bool(ok); print(('[ok]     ' if ok else '[FAILED] ') + name + '   ' + info, flush=True)


co = np.arange(12) // 4; Id = np.eye(12); Sm = (co[:, None] == co[None, :]) - Id; K = 2 * Id + (1 - Id - Sm); One = np.ones((12, 12))
A, B, C = np.meshgrid(range(12), range(12), range(12), indexing='ij'); MK = 'abcyz'; mirror = str.maketrans('bcyz', 'cbzy')

# ---------------------------------------------------------------- patterns, named as in the certificate
def splittings(s):
    if not s: return [[]]
    out = []
    for r in range(len(s)):
        for rest in itertools.combinations(s[1:], r):
            left = [x for x in s[1:] if x not in rest]; out += [[s[0] + ''.join(rest)] + p for p in splittings(''.join(left))]
    return out


PAT = []
for p in splittings(MK):                                                         # the first block is the one of a
    for fl in itertools.product(' +*', repeat=len(p) - 1): PAT.append((tuple(p), (' ',) + fl))
name = lambda P: '|'.join((b + f).strip() for b, f in sorted(zip(*P)))
NAME = [name(P) for P in PAT]; IX = {n: i for i, n in enumerate(NAME)}; N = len(PAT)
MIR = [IX[name((tuple(''.join(sorted(b.translate(mirror))) for b in P[0]), P[1]))] for P in PAT]


def pattern_law(P):
    ker = {' ': One, '+': K, '*': Id}; W = np.ones((12, 12, 12)); at = {}
    for blk in zip(*P):
        for m in blk[0]: at[m] = blk
    if at['b'] is at['a']: W = W * Id[A, B]
    if at['c'] is at['a']: W = W * Id[A, C]
    if at['c'] is at['b']: W = W * Id[B, C]
    for b, f in list(zip(*P))[1:]:
        if 'b' in b: W = W * ker[f][A, B]
        elif 'c' in b: W = W * ker[f][A, C]
    ray = lambda m: next((R for t, R in zip('abc', (A, B, C)) if t in at[m][0]), None)
    if ray('y') is not None: W = W * K[B, ray('y')]
    if ray('z') is not None: W = W * K[C, ray('z')]
    if ray('y') is None and at['z'] is at['y']: W = W * np.einsum('bs,cs,as->abc', K, K, ker[at['y'][1]])
    else:
        if ray('y') is None: W = W * (K @ ker[at['y'][1]].T)[B, A]
        if ray('z') is None: W = W * (K @ ker[at['z'][1]].T)[C, A]
    return W


LAW = np.array([pattern_law(P) for P in PAT]); PAIR = [(A, B), (A, C), (B, C)]
FUN = [(QBAR - Sm[A, B] * Sm[A, C] * Sm[B, C])] + [Id[u, v] - Sm[u, v] / 3 - .04 for u, v in PAIR] + [1.5 * (Id + Sm)[u, v] - .5 - .01 for u, v in PAIR]
MASS = LAW.sum((1, 2, 3)); NUM = np.array([(LAW * f).sum((1, 2, 3)) for f in FUN]).T

# ---------------------------------------------------------------- open sets as arrays: reachability of all vertices, all configurations at once
def reach(n, always, opt, bits):
    R = np.zeros((len(bits), n, n), np.float32); R[:, range(n), range(n)] = 1
    for u, v in always: R[:, u, v] = R[:, v, u] = 1
    for j, (u, v) in enumerate(opt): R[:, u, v] = np.maximum(R[:, u, v], bits[:, j]); R[:, v, u] = R[:, u, v]
    for _ in range(4): R = np.minimum(R @ R, 1)
    return R > .5


ALLBITS = {k: np.array(list(itertools.product((0, 1), repeat=k)), np.float32).reshape(2 ** k, k) for k in range(13)}
KN, KH = 12., (9. if BREAK != 'kappa' else 12.)


def four(q, n, always, edges, bw, hosts, ghosts_free, ghosts_open):
    """P-weights (unnormalised) of: everything, E, F, E and F, in the comparison measure of inequality q.
    marks are vertices 0..4 (a,b,c,y,z); edges with odds bw may be open; hosts: vertices with an edge from a; the ghost edges are free or open"""
    wire = [(MK.index(b[0]), MK.index(m)) for b in q['wiring'].split('|') for m in b[1:]]; extra = [MK.index(m) for m in q['extra']]
    opt = list(edges) + [(0, h) for h in ghosts_free + extra]; bits = ALLBITS[len(opt)]; m = len(edges)
    R = reach(n, list(always) + wire + [(0, h) for h in ghosts_open], opt, bits); R0 = reach(n, list(always) + wire, edges, bits[:, :m])
    H = list(hosts) + extra; w = np.ones(len(bits))
    for j in range(m): w = w * np.where(bits[:, j] > 0, bw[j], 1.)
    for v in range(n):
        root = ~R[:, v, :v].any(1); hasa = R[:, v, 0]; hash_ = R[:, v][:, H].any(1); w = w * np.where(root & ~hasa, np.where(hash_, KH, KN), 1.)
    if q['apart']: w = w * ~R[:, MK.index(q['apart'][0]), MK.index(q['apart'][1])]
    ev = []
    for e in q['events']:
        T = R if e[1] == '=' else R0; u = MK.index(e[0]); ev.append(T[:, u, MK.index(e[2])] if e[2] != 'x' else T[:, u, 0] | T[:, u][:, H].any(1))
    return np.array([w.sum(), (w * ev[0]).sum(), (w * ev[1]).sum(), (w * ev[0] * ev[1]).sum()])


INE = [dict(q) for q in D['inequalities']]; swap = lambda s: s.translate(mirror)
MIN = [dict(q, wiring='|'.join(swap(b) for b in q['wiring'].split('|')), extra=swap(q['extra']), apart=swap(q['apart']), events=[swap(e) for e in q['events']]) for q in INE]
if BREAK == 'ineq':
    for L in (INE, MIN): L[0]['kind'] = 'neg'
BOTH = INE + MIN; SIG = np.array([-1. if q['kind'] == 'neg' else 1. for q in BOTH]); MULT = np.array([float(q['multiplier']) for q in INE] * 2)
if BREAK == 'cert': MULT[0] = MULT[len(INE)] = MULT[0] / 2

U = np.zeros((len(BOTH), N, 4))                                                     # the four weights as linear functions of the pattern weights
for i, P in enumerate(PAT):
    al, hs, fr, op, n = [], [], [], [], 5
    for b, f in zip(*P):
        al += [(MK.index(b[0]), MK.index(m)) for m in b[1:]]
        if f != ' ': al.append((MK.index(b[0]), n)); hs.append(n); (fr if f == '+' else op).append(n); n += 1
    for j, q in enumerate(BOTH): U[j, i] = four(q, n, al, [], [], hs, fr, op)

# ---------------------------------------------------------------- C1: all coefficients
X = np.zeros((N, 7)); have = np.zeros(N, bool)
for row in D['multipliers']:
    i = IX[row[0]]; l = float(row[1]); v = np.array([l] + ([-17 / 600 * l] * 3 + [73 / 900 * l] * 3 if len(row) == 2 else [float(x) for x in row[2:]])); u = v[[0, 2, 1, 3, 5, 4, 6]]
    if MIR[i] == i: v = u = (v + u) / 2
    X[i], X[MIR[i]] = v, u; have[[i, MIR[i]]] = True
R = (X * MASS[:, None]) @ NUM.T
for j in range(len(BOTH)): R -= SIG[j] * MULT[j] * (np.outer(U[j, :, 3], U[j, :, 0]) - np.outer(U[j, :, 1], U[j, :, 2]))
R = R + R.T; low = (R / np.outer(MASS, MASS)).min()
report('C  %d patterns, multipliers for all, all l>0; coefficients of the certificate' % N, have.all() and X[:, 0].min() > 0 and low > 0, 'smallest per unit of mass %.4e' % low)

# ---------------------------------------------------------------- random graphs
def random_graph():
    k = int(rng.integers(1, 4)); h = int(rng.integers(0, 2)) if k < 3 else 0; n = 5 + k + h; E = [e for e in itertools.combinations(range(n), 2) if rng.random() < .35]
    rng.shuffle(E); E = [tuple(int(x) for x in e) for e in E[:int(rng.integers(4, 9))]]; return k, n, E, [float(10 ** rng.uniform(-1.5, 3)) for _ in E]


def direct(k, n, E, w):
    L = 'abcdefghijkl'; sub, ops = [], []
    for u, v, M in [(1, 3, K), (2, 4, K)] + [(0, 5 + i, K) for i in range(k)] + [(u, v, 1 + x * Id) for (u, v), x in zip(E, w)]: sub.append(L[u] + L[v]); ops.append(M)
    for i in range(n): sub.append(L[i]); ops.append(np.ones(12))
    return np.einsum(','.join(sub) + '->abc', *ops, optimize='greedy')


def pattern_weights(k, n, E, w):
    bits = ALLBITS[len(E)]; R = reach(n, [], E, bits); p = np.zeros(N)
    for c in range(len(bits)):
        wt = float(np.prod([x if b else 1. for b, x in zip(bits[c], w)])); done = set(); blocks = []
        for v in range(n):
            if v in done: continue
            cl = [int(u) for u in np.flatnonzero(R[c, v])]; done |= set(cl); marks = ''.join(MK[u] for u in cl if u < 5); nh = sum(5 <= u < 5 + k for u in cl)
            if 'a' in marks: wt *= 2. ** nh; blocks.append([(marks, ' ', 1.)])
            elif marks: blocks.append([(marks, ' ', 1.)] if nh == 0 else [(marks, '+', 1.)] + ([(marks, '*', 2. ** nh - 2)] if nh > 1 else []))
            else: wt *= 2. ** nh + 8 if nh else 12.
        for ch in itertools.product(*blocks): p[IX['|'.join((b + f).strip() for b, f, _ in sorted(ch))]] += wt * np.prod([x[2] for x in ch])
    return p


devA = devB = devC = 0.; worst = 9.; ng = cnt = 0; gap = 9.
while ng < 400 and time.time() - t0 < 420:
    k, n, E, w = random_graph(); W = direct(k, n, E, w); p = pattern_weights(k, n, E, w); ng += 1; devA = max(devA, np.abs(np.tensordot(p, LAW, 1) - W).max() / W.max())
    cov = np.zeros(len(BOTH)); hosts = list(range(5, 5 + k))
    for j, q in enumerate(BOTH):
        g = four(q, n, [], E, w, hosts, hosts, []); h = p @ U[j]; devB = max(devB, np.abs(g - h).max() / max(h[0], 1e-300) if h[0] > 0 else abs(g).max()); cov[j] = g[3] * g[0] - g[1] * g[2]; cnt += 1
        if g[0] > 0: worst = min(worst, SIG[j] * cov[j] / g[0] ** 2)
    left = sum((p * MASS * X[:, t]).sum() * (W * FUN[t]).sum() for t in range(7)) - (SIG * MULT * cov).sum(); right = p @ R @ p / 2; tot = (p * MASS).sum() ** 2
    devC = max(devC, abs(left - right) / tot); gap = min(gap, right / tot)
report('A  law of the graph against the sum over patterns', devA < 1e-10, '%d graphs, largest relative deviation %.1e' % (ng, devA))
report('B  the four probabilities on the graph against the pattern weights', devB < 1e-10, '%d inequality values, largest deviation %.1e' % (cnt, devB))
report('B  sign of every inequality on the graphs', worst > -1e-12, 'smallest value %.1e' % worst)
report('C  identity on the graphs, right side positive', devC < 1e-9 and gap > 0, 'largest deviation %.1e, smallest right side %.2e' % (devC, gap))
print('%.0f s' % (time.time() - t0)); print('RESULT: ' + ('as stated' if allok else 'FAILED')); sys.exit(0 if allok else 1)
