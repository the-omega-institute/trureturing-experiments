#!/usr/bin/env python3
"""Replay for feistel-network-relabelling-symmetry-and-reversal.md.

Networks of 12-bit Feistel cells (book sections 38.53 and 38.54): which
relabellings of cells and axes commute with the dynamics, the staggered
rotation of the 2x2x2 cube, rotations in place and balance, the full symmetry
group for one label per direction on cubes and tori, time reversal as the
opposite turn of the private digits, and the obstruction to reversing public
histories.

Every check recomputes a statement of the note from the definitions in its
Section 2.  Checks labelled "sampled" or "random" use worlds, labels or
networks drawn from a fixed seed; they support a statement on the drawn inputs and do not
prove it.  Checks labelled "computed" replay results that the note states as
computed only.  Theorem H(3) rests on the check of the 64 label sets below.
Everything else is exhaustive over the stated finite range.

Standard library only, deterministic, reads no files.  Prints one line per
check and ends with '<N> checks, <F> failures'; exit status 1 on failure.
"""
import itertools
import random
import sys
from collections import Counter, deque

N_CHECKS = 0
N_FAILS = 0


def check(claim, got, expected=True):
    global N_CHECKS, N_FAILS
    N_CHECKS += 1
    if got == expected:
        print("ok   " + claim)
    else:
        N_FAILS += 1
        print("FAIL %s: got %r, expected %r" % (claim, got, expected))


rng = random.Random(38541)

# ---------------------------------------------------------------- the cell
# state h = p + 8 n + 64 u;  bit k of a public word is (b >> k) & 1;
# digit k of a private word is (u >> 2k) & 3.


def bit(b, k):
    return (b >> (k % 3)) & 1


def digit(u, k):
    return (u >> (2 * (k % 3))) & 3


def gamma(m, x, y):
    return (0, 1, x, 1 - x * y)[m]


FT = [[sum(gamma(digit(u, k), bit(n, k + 1), bit(n, k + 2)) << k for k in range(3))
       for u in range(64)] for n in range(8)]
r = (1, 3, 2, 0)            # 0 -> 1 -> 3 -> 0, 2 -> 2
mu = (0, 2, 3, 1)           # multiplication by omega in F_4
RT = [sum(r[digit(u, k)] << (2 * k) for k in range(3)) for u in range(64)]
MT = [sum(mu[digit(u, k)] << (2 * k) for k in range(3)) for u in range(64)]
RINV = [0] * 64
for _u in range(64):
    RINV[RT[_u]] = _u


def phi(E, D, h, rt=RT):
    p, n, u = h & 7, (h >> 3) & 7, h >> 6
    return n | ((p ^ FT[n][u] ^ E) << 3) | (rt[u ^ D] << 6)


def phi_inv_book(E, D, h):
    # inverse as written in (38.53.4)
    p1, n1, u1 = h & 7, (h >> 3) & 7, h >> 6
    u = RT[RT[u1]] ^ D
    return (n1 ^ FT[p1][u] ^ E) | (p1 << 3) | (u << 6)


def phi_flat(E, D, h):
    return phi(E, D, h, RINV)


def beta_cell(E, h):
    p, n, u = h & 7, (h >> 3) & 7, h >> 6
    return (p ^ FT[n][u] ^ E) | (n << 3) | (u << 6)


print("# Section 2: the cell")
check("R^3 = id on all 64 words", all(RT[RT[RT[u]]] == u for u in range(64)))
check("42 is the only fixed point of R", [u for u in range(64) if RT[u] == u], [42])
check("R has 21 cycles of length 3 besides the fixed point",
      Counter(len({u, RT[u], RT[RT[u]]}) for u in range(64)), Counter({3: 63, 1: 1}))
check("R(0) = 21, R(21) = 63, R(63) = 0", (RT[0], RT[21], RT[63]), (21, 63, 0))
check("r(m) = mu(m) xor 1 for m = 0..3", all(r[m] == mu[m] ^ 1 for m in range(4)))
check("mu is xor-linear, mu^3 = id and mu^2 + mu + id = 0",
      all(mu[a ^ b] == mu[a] ^ mu[b] and mu[mu[mu[a]]] == a and mu[mu[a]] ^ mu[a] ^ a == 0
          for a in range(4) for b in range(4)))
check("R(u) = M(u) xor 21 for all u", all(RT[u] == MT[u] ^ 21 for u in range(64)))
check("for every control e, U(u) = R(u xor e) satisfies U^3 = id",
      all(RT[RT[RT[u ^ e] ^ e] ^ e] == u for e in range(64) for u in range(64)))
check("for every control e, U(u) = R(u xor e) has exactly one fixed point",
      all(sum(RT[u ^ e] == u for u in range(64)) == 1 for e in range(64)))
ok = True
for E in range(8):
    for D in range(64):
        img = [phi(E, D, h) for h in range(4096)]
        if len(set(img)) != 4096 or any(phi_inv_book(E, D, img[h]) != h for h in range(4096)):
            ok = False
check("every Phi_{E,D} is a bijection with the inverse (38.53.4), all 512 x 4096", ok)
check("Phi_{0,0} fixes the state (0,0,42), number 2688", phi(0, 0, 2688), 2688)

# ---------------------------------------------------------------- axis permutations
PERMS = list(itertools.permutations(range(3)))   # t[k] = image of axis k
ID = (0, 1, 2)
RHO = (1, 2, 0)
RHO2 = (2, 0, 1)
ROT = [ID, RHO, RHO2]
SIG = (1, 0, 2)                                  # (0 1)


def comp(a, b):
    return tuple(a[b[k]] for k in range(3))


def pinv(a):
    out = [0] * 3
    for k in range(3):
        out[a[k]] = k
    return tuple(out)


def sgn(t):
    return 1 if t in ROT else -1


def act3(t, b):
    o = 0
    for k in range(3):
        if (b >> k) & 1:
            o |= 1 << t[k]
    return o


def actu(t, u):
    o = 0
    for k in range(3):
        o |= digit(u, k) << (2 * t[k])
    return o


def acth(t, h):
    return act3(t, h & 7) | (act3(t, (h >> 3) & 7) << 3) | (actu(t, h >> 6) << 6)


ACT3 = {t: tuple(act3(t, b) for b in range(8)) for t in PERMS}
ACTU = {t: tuple(actu(t, u) for u in range(64)) for t in PERMS}
ACTH = {t: [acth(t, h) for h in range(4096)] for t in PERMS}


def as_perm(f):
    cand = [t for t in PERMS if all(act3(t, b) == f(b) for b in range(8))]
    return cand[0] if len(cand) == 1 else None


def sXY(b):
    return ((b >> 1) & 1) | ((b & 1) << 1) | (b & 4)


def sYZ(b):
    return (b & 1) | (((b >> 2) & 1) << 1) | (((b >> 1) & 1) << 2)


def rhoL(b):
    return ((b >> 2) & 1) | ((b & 1) << 1) | (((b >> 1) & 1) << 2)


S_XY, S_YZ, RHO_L = as_perm(sXY), as_perm(sYZ), as_perm(rhoL)
print("# Lemma 1: axis permutations")
check("the book's sigma_XY, sigma_YZ, rho_L are (0 1), (1 2) and rho",
      (S_XY, S_YZ, RHO_L), ((1, 0, 2), (0, 2, 1), RHO))
check("the book's example: sigma_XY(sigma_YZ(1)) = 2 and sigma_YZ(sigma_XY(1)) = 4",
      (sXY(sYZ(1)), sYZ(sXY(1))), (2, 4))
check("tau . e_k = e_{tau(k)} for all tau, k",
      all(act3(t, 1 << k) == 1 << t[k] for t in PERMS for k in range(3)))
check("axis permutations are xor-linear on public and private words",
      all(act3(t, a ^ b) == act3(t, a) ^ act3(t, b) for t in PERMS for a in range(8) for b in range(8))
      and all(actu(t, a ^ b) == actu(t, a) ^ actu(t, b) for t in PERMS for a in range(64) for b in range(64)))
check("R commutes with every digit permutation",
      all(RT[actu(t, u)] == actu(t, RT[u]) for t in PERMS for u in range(64)))
f_equiv = sorted(t for t in PERMS
                    if all(FT[act3(t, n)][actu(t, u)] == act3(t, FT[n][u]) for n in range(8) for u in range(64)))
check("F(tau n, tau u) = tau F(n, u) for all n, u holds exactly for the three rotations tau", f_equiv, sorted(ROT))
check("s t s^-1 = t^{sgn s} for all s in S_3, t in C_3",
      all(comp(comp(s, t), pinv(s)) == (t if sgn(s) == 1 else pinv(t)) for s in PERMS for t in ROT))
check("the transpositions are (0 1) = sigma, (0 2) = rho sigma, (1 2) = rho^2 sigma",
      (comp(ROT[0], SIG), comp(ROT[1], SIG), comp(ROT[2], SIG)), ((1, 0, 2), (2, 1, 0), (0, 2, 1)))
fixed3 = [u for u in range(64) if actu(RHO, u) == u]
check("the private words fixed by rho are 0, 21, 42, 63", fixed3, [0, 21, 42, 63])


# ---------------------------------------------------------------- networks
class Net:
    """cells 0..V-1; lab[(i, j)] is the permutation through which cell i reads n_j."""

    def __init__(self, V, lab):
        self.V = V
        self.lab = dict(lab)
        for (i, j) in self.lab:
            assert i != j and (j, i) in self.lab
        self.nbr = [sorted(j for j in range(V) if (i, j) in self.lab) for i in range(V)]
        self.adj = [set(x) for x in self.nbr]
        self.tab = {e: ACT3[s] for e, s in self.lab.items()}
        self.rows = [[self.tab[(i, j)] for j in self.nbr[i]] for i in range(V)]

    def E(self, ns, i):
        e = 0
        for j, t in zip(self.nbr[i], self.rows[i]):
            e ^= t[ns[j]]
        return e

    def psi(self, c, W, rt=RT):
        ns = [(h >> 3) & 7 for h in W]
        return [phi(self.E(ns, i), c[i], W[i], rt) for i in range(self.V)]

    def psi_inv(self, c, W):
        # (38.54.2): the field is rebuilt from the words p', which are the words n before the tick
        ps = [h & 7 for h in W]
        return [phi_inv_book(self.E(ps, i), c[i], W[i]) for i in range(self.V)]

    def beta(self, W):
        ns = [(h >> 3) & 7 for h in W]
        return [beta_cell(self.E(ns, i), W[i]) for i in range(self.V)]


def mknet(V, und):
    lab = {}
    for (i, j), (a, b) in und.items():
        lab[(i, j)] = a
        lab[(j, i)] = b
    return Net(V, lab)


def relabel(g, W):
    pi, tau = g
    out = [0] * len(W)
    for i, h in enumerate(W):
        out[pi[i]] = ACTH[tau[i]][h]
    return out


def relabel_c(g, c):
    pi, tau = g
    out = [0] * len(c)
    for i, d in enumerate(c):
        out[pi[i]] = ACTU[tau[i]][d]
    return out


def relabel_pub(g, ns):
    pi, tau = g
    out = [0] * len(ns)
    for i, v in enumerate(ns):
        out[pi[i]] = ACT3[tau[i]][v]
    return out


def g_mul(g, h):  # g o h
    pg, tg = g
    ph, th = h
    return (tuple(pg[ph[i]] for i in range(len(ph))), tuple(comp(tg[ph[i]], th[i]) for i in range(len(ph))))


def is_aut(net, pi):
    return all((pi[j] in net.adj[pi[i]]) == (j in net.adj[i]) for i in range(net.V) for j in range(net.V) if i != j)


def criterion(net, g):
    """condition 3 of Theorem A."""
    pi, tau = g
    if any(t not in ROT for t in tau):
        return False
    if not is_aut(net, pi):
        return False
    return all(comp(comp(tau[i], s), pinv(tau[j])) == net.lab[(pi[i], pi[j])] for (i, j), s in net.lab.items())


def samples(V, k, seed):
    rr = random.Random(seed)
    return [([rr.randrange(4096) for _ in range(V)], [rr.randrange(64) for _ in range(V)]) for _ in range(k)]


def world_test(net, g, smp):
    """g Psi_c W = Psi_{gc} g W on the sampled (W, c)."""
    for W, c in smp:
        if relabel(g, net.psi(c, W)) != net.psi(relabel_c(g, c), relabel(g, W)):
            return False
    return True


def bfs_order(net, root=0):
    par = {root: None}
    order = [root]
    for v in order:
        for w in net.nbr[v]:
            if w not in par:
                par[w] = v
                order.append(w)
    return order, par


def taus_for(net, pi, order, par, starts=PERMS):
    """all tau in S_3^V meeting the edge condition for pi (connected net), filtered to C_3^V."""
    out = []
    for t0 in starts:
        tau = {order[0]: t0}
        for v in order[1:]:
            u = par[v]
            # tau_u s_uv tau_v^-1 = s_{pi u, pi v}  =>  tau_v = s_{pi u pi v}^-1 tau_u s_uv
            tau[v] = comp(comp(pinv(net.lab[(pi[u], pi[v])]), tau[u]), net.lab[(u, v)])
        tt = tuple(tau[i] for i in range(net.V))
        if all(t in ROT for t in tt) and all(comp(comp(tt[i], s), pinv(tt[j])) == net.lab[(pi[i], pi[j])]
                                            for (i, j), s in net.lab.items()):
            out.append(tt)
    return out


# ---------------------------------------------------------------- Theorem A
print("# Theorem A: symmetries on small networks")
small = [
    ("one free cell", Net(1, {})),
    ("two free cells", Net(2, {})),
    ("edge (01),(01)", mknet(2, {(0, 1): (SIG, SIG)})),
    ("edge (01),(12)", mknet(2, {(0, 1): (SIG, S_YZ)})),
    ("edge rho,rho", mknet(2, {(0, 1): (RHO, RHO)})),
    ("edge rho,rho^2", mknet(2, {(0, 1): (RHO, RHO2)})),
    ("edge rho,(01)", mknet(2, {(0, 1): (RHO, SIG)})),
    ("path (01)", mknet(3, {(0, 1): (SIG, SIG), (1, 2): (SIG, SIG)})),
    ("triangle (01)", mknet(3, {(0, 1): (SIG, SIG), (1, 2): (SIG, SIG), (0, 2): (SIG, SIG)})),
    ("triangle (01),(12),rho", mknet(3, {(0, 1): (SIG, SIG), (1, 2): (S_YZ, S_YZ), (0, 2): (RHO, RHO)})),
    ("triangle id", mknet(3, {(0, 1): (ID, ID), (1, 2): (ID, ID), (0, 2): (ID, ID)})),
    ("path asymmetric", mknet(3, {(0, 1): ((2, 1, 0), RHO), (1, 2): (ID, S_YZ)})),
]
for name, net in small:
    smp = samples(net.V, 25, 100 + net.V)
    mism = 0
    nsym = 0
    for pi in itertools.permutations(range(net.V)):
        for tau in itertools.product(PERMS, repeat=net.V):
            g = (pi, tau)
            a = criterion(net, g)
            nsym += a
            if a != world_test(net, g, smp):
                mism += 1
    check("Theorem A on %s: criterion = world test (sampled) for all %d relabellings; %d symmetries"
          % (name, len(list(itertools.permutations(range(net.V)))) * 6 ** net.V, nsym), mism, 0)
# the target control is forced: c' = gc (u-part); on the mixed triangle, sampled
net = small[9][1]
G_tri = [(pi, tau) for pi in itertools.permutations(range(3)) for tau in itertools.product(PERMS, repeat=3)
         if criterion(net, (pi, tau))]
bad = 0
for g in G_tri:
    for W, c in samples(3, 4, 7):
        lhs = relabel(g, net.psi(c, W))
        gc = relabel_c(g, c)
        for k in range(3):
            for d in range(64):
                c2 = list(gc)
                c2[k] = d
                if (net.psi(c2, relabel(g, W)) == lhs) != (d == gc[k]):
                    bad += 1
check("Theorem A: on the mixed triangle (%d symmetries) g Psi_c = Psi_{c'} g holds exactly for c' = gc "
      "among all c' that differ from gc in one cell (sampled)" % len(G_tri), bad, 0)

# ---------------------------------------------------------------- Theorem B
print("# Theorem B: rotations in place and balance")


def balanced(net):
    """every closed walk (backtracking allowed) has sign product +1: double-cover test."""
    for root in range(net.V):
        seen = {(root, 1)}
        dq = deque([(root, 1)])
        while dq:
            v, sg = dq.popleft()
            for w in net.nbr[v]:
                st = (w, sg * sgn(net.lab[(v, w)]))
                if st not in seen:
                    seen.add(st)
                    dq.append(st)
        if (root, -1) in seen:
            return False
    return True


def kernel_bruteforce(net):
    V = net.V
    idp = tuple(range(V))
    return [tau for tau in itertools.product(ROT, repeat=V) if criterion(net, (idp, tau))]


ok_r = True
ok_lit = True
nbal = 0
for trial in range(150):
    V = rng.randint(2, 7)
    while True:
        edges = [(i, j) for i in range(V) for j in range(i + 1, V) if rng.random() < 0.5]
        nb = {i: set() for i in range(V)}
        for i, j in edges:
            nb[i].add(j)
            nb[j].add(i)
        seen, st = {0}, [0]
        while st:
            v = st.pop()
            for w in nb[v]:
                if w not in seen:
                    seen.add(w)
                    st.append(w)
        if len(seen) == V:
            break
    und = {}
    for i, j in edges:
        a = rng.choice(PERMS)
        und[(i, j)] = (a, a if trial % 2 == 0 else rng.choice(PERMS))
    net = mknet(V, und)
    ker = kernel_bruteforce(net)
    bal = balanced(net)
    nbal += bal
    nontriv = [t for t in ker if all(x != ID for x in t)]
    if len(ker) != (3 if bal else 1) or (len(nontriv) == 2) != bal:
        ok_r = False
    if bal and trial < 60:
        g = (tuple(range(V)), nontriv[0])
        if not world_test(net, g, samples(V, 8, trial)):
            ok_r = False
        # literal commutation g Psi_c = Psi_c g holds iff every c_i is in {0,21,42,63}
        W = [rng.randrange(4096) for _ in range(V)]
        c_in = [rng.choice(fixed3) for _ in range(V)]
        c_out = list(c_in)
        c_out[rng.randrange(V)] = rng.choice([u for u in range(64) if u not in fixed3])
        if relabel_c(g, c_in) != c_in or relabel_c(g, c_out) == c_out:
            ok_lit = False
        if relabel(g, net.psi(c_in, W)) != net.psi(c_in, relabel(g, W)):
            ok_lit = False
check("150 random connected networks (%d balanced): G_0 over all of C_3^V is C_3 iff balanced, "
      "trivial otherwise; members pass world tests (sampled)" % nbal, ok_r)
check("a nontrivial rotation in place satisfies g Psi_c = Psi_c g with the same control exactly for c in "
      "{0,21,42,63}^V (sampled)", ok_lit)


def torus(Ls, s, back_inverse=False):
    cells = list(itertools.product(*[range(L) for L in Ls]))
    idx = {x: k for k, x in enumerate(cells)}
    lab = {}
    for x in cells:
        for d, L in enumerate(Ls):
            y = list(x)
            y[d] = (y[d] + 1) % L
            i, j = idx[x], idx[tuple(y)]
            if L == 2:
                lab[(i, j)] = s[d]
                lab[(j, i)] = s[d]
            else:
                lab[(i, j)] = s[d]
                lab[(j, i)] = pinv(s[d]) if back_inverse else s[d]
    return Net(len(cells), lab), cells


def g0_size(net):
    order, par = bfs_order(net)
    return len(taus_for(net, tuple(range(net.V)), order, par, starts=ROT))


ok_t = True
ntor = 0
for D, Lr in ((1, range(2, 8)), (2, range(2, 7)), (3, range(2, 4))):
    for Ls in itertools.product(Lr, repeat=D):
        for s in itertools.product(PERMS, repeat=D):
            pred = all(sgn(s[d]) == 1 or Ls[d] % 2 == 0 for d in range(D))
            for bi in (False, True):
                net, _ = torus(Ls, s, bi)
                k = g0_size(net)
                ntor += 1
                if k != (3 if pred else 1) or balanced(net) != pred:
                    ok_t = False
check("%d tori with at most 3 directions, label s_d or s_d^-1 backwards: rotations in place exist iff every "
      "direction labelled by a transposition has even length" % ntor, ok_t)
ok_th = True
for Ls in ((2, 4), (4, 3), (6,), (2, 2, 2), (2, 3, 2)):
    for s in itertools.product(PERMS, repeat=len(Ls)):
        if not all(sgn(s[d]) == 1 or Ls[d] % 2 == 0 for d in range(len(Ls))):
            continue
        net, cells = torus(Ls, s)
        th = [1] * net.V
        for k, x in enumerate(cells):
            for d in range(len(Ls)):
                if sgn(s[d]) == -1 and x[d] % 2:
                    th[k] = -th[k]
        if any(th[i] * th[j] != sgn(t) for (i, j), t in net.lab.items()):
            ok_th = False
check("5 torus shapes: theta(x) = prod of (-1)^{x_d} over the odd directions satisfies theta(i)theta(j) = sgn s_ij", ok_th)
ok_g = True
for Ls in ((5,), (3, 4), (2, 3, 3)):
    for s in itertools.product(PERMS, repeat=len(Ls)):
        cells = list(itertools.product(*[range(L) for L in Ls]))
        idx = {x: k for k, x in enumerate(cells)}
        und = {}
        for x in cells:
            for d in range(len(Ls)):
                if x[d] + 1 < Ls[d]:
                    y = list(x)
                    y[d] += 1
                    und[(idx[x], idx[tuple(y)])] = (s[d], s[d])
        net = mknet(len(cells), und)
        if not balanced(net) or g0_size(net) != 3:
            ok_g = False
check("boxes of Z^m (5; 3x4; 2x3x3), every choice of one label per direction: balanced, |G_0| = 3", ok_g)
tri = mknet(3, {(0, 1): (SIG, SIG), (1, 2): (SIG, SIG), (0, 2): (SIG, SIG)})
Gt = [(pi, tau) for pi in itertools.permutations(range(3)) for tau in itertools.product(PERMS, repeat=3)
      if criterion(tri, (pi, tau))]
check("triangle with (0 1) on every edge: not balanced, 6 symmetries, every tau_i = 1",
      (balanced(tri), len(Gt), all(all(t == ID for t in tau) for _, tau in Gt)), (False, 6, True))

# ---------------------------------------------------------------- cube
print("# Theorems D and E: the cube")


def cube_net(s1, s2, s4):
    lab = {}
    for i in range(8):
        lab[(i, i ^ 1)] = s1
        lab[(i, i ^ 2)] = s2
        lab[(i, i ^ 4)] = s4
    return Net(8, lab)


book = cube_net(S_XY, S_YZ, RHO_L)
AUT = [pi for pi in itertools.permutations(range(8)) if is_aut(book, pi)]


def pmap(P, x):
    return sum(1 << P[k] for k in range(3) if (x >> k) & 1)


check("Aut(Q_3) has 48 elements, all of the form x -> Px xor a",
      (len(AUT), sorted(AUT) == sorted({tuple(pmap(P, x) ^ a for x in range(8)) for P in PERMS for a in range(8)})),
      (48, True))
corder, cpar = bfs_order(book)
G = [(pi, tau) for pi in AUT for tau in taus_for(book, pi, corder, cpar)]
GS = set(G)


def theta(i):
    return 1 if ((i & 1) + ((i >> 1) & 1)) % 2 == 0 else -1


def g_at(a, t):
    return (tuple(i ^ a for i in range(8)), tuple(t if theta(i) == 1 else pinv(t) for i in range(8)))


expected = {g_at(a, t) for a in range(8) for t in ROT}
check("book cube: the symmetries (exhaustive over S_8 x S_3^8) are the 24 maps g_{a,t}",
      (len(G), GS == expected), (24, True))
check("g_{a,t} g_{b,u} = g_{a xor b, t^{theta(b)} u} for all pairs",
      all(g_mul(g_at(a, t), g_at(b, u)) == g_at(a ^ b, comp(t if theta(b) == 1 else pinv(t), u))
          for a in range(8) for b in range(8) for t in ROT for u in ROT))
check("the 24 symmetries pass world tests (sampled)",
      all(world_test(book, g, samples(8, 6, 11)) for g in G))
IDG = (tuple(range(8)), tuple([ID] * 8))


def order(g):
    k, x = 1, g
    while x != IDG:
        x = g_mul(x, g)
        k += 1
    return k


ords = Counter(order(g) for g in G)
check("element orders 1, 2, 3, 6 occur 1, 15, 2, 6 times", ords, Counter({1: 1, 2: 15, 3: 2, 6: 6}))
check("the elements of order 3 are the staggered rotation and its inverse",
      {g for g in G if order(g) == 3}, {g_at(0, RHO), g_at(0, RHO2)})
check("staggered rotation: cells 0,3,4,7 turn k -> k+1, cells 1,2,5,6 turn k -> k-1",
      g_at(0, RHO)[1], tuple(RHO if i in (0, 3, 4, 7) else RHO2 for i in range(8)))
center = {z for z in G if all(g_mul(z, x) == g_mul(x, z) for x in G)}
K = {g_at(a, ID) for a in (0, 3, 4, 7)}
H = {g_at(a, t) for a in (0, 1) for t in ROT}
C = {g_at(0, t) for t in ROT}
T = {g_at(a, ID) for a in range(8)}
inv = {g: next(h for h in G if g_mul(g, h) == IDG) for g in G}
check("the centre is K = translations by 0, 3, 4, 7", center, K)
check("H = {g_{a,t} : a in {0,1}} is a nonabelian subgroup of order 6",
      (all(g_mul(a, b) in H for a in H for b in H), any(g_mul(a, b) != g_mul(b, a) for a in H for b in H)),
      (True, True))
check("G = H x K", (H & K == {IDG}, {g_mul(h, k) for h in H for k in K} == GS), (True, True))
check("G = C x| T with C normal and T elementary abelian of order 8",
      (all(g_mul(g_mul(x, c), inv[x]) in C for x in G for c in C), C & T == {IDG},
       {g_mul(c, t) for c in C for t in T} == GS,
       all(g_mul(a, b) == g_mul(b, a) and g_mul(a, a) == IDG for a in T for b in T)),
      (True, True, True, True))
check("G acts simply transitively on the 24 wires (cell, axis)",
      sorted((g[0][0], g[1][0][0]) for g in G), sorted((i, k) for i in range(8) for k in range(3)))
uniform = (tuple(range(8)), tuple([RHO] * 8))
Wx = [0] * 8
Wx[1] = 1 << 3
lhs = relabel(uniform, book.psi([0] * 8, Wx))
rhs = book.psi([0] * 8, relabel(uniform, Wx))
check("uniform rotation: not a symmetry; witness n_1 = 1 gives public word 4 versus 1 at cell 0",
      (uniform in GS, criterion(book, uniform), (lhs[0] >> 3) & 7, (rhs[0] >> 3) & 7), (False, False, 4, 1))
c1 = [1] + [0] * 7
check("stabiliser of the control 0 is all of G; of the control (1,0,...,0) it is trivial",
      (sum(relabel_c(g, [0] * 8) == [0] * 8 for g in G), sum(relabel_c(g, c1) == c1 for g in G)), (24, 1))
# random relabellings: criterion, membership and world test agree
agree = True
for _ in range(200):
    pi = tuple(rng.sample(range(8), 8)) if rng.random() < 0.5 else rng.choice(AUT)
    tau = tuple(rng.choice(PERMS) if rng.random() < 0.3 else rng.choice(ROT) for _ in range(8))
    g = (pi, tau)
    red = criterion(book, g)
    if red != (g in GS) or red != world_test(book, g, samples(8, 10, 5)):
        agree = False
check("200 random relabellings of the cube: criterion, membership and world test agree (sampled)", agree)


def code(t):
    for c in range(3):
        if t == ROT[c] or t == comp(ROT[c], SIG):
            return c


def P_of(s, lens=None):
    """the set P(s) of Theorem C (lens: lengths that P must preserve; None = all equal)."""
    D = len(s)
    out = []
    for P in itertools.permutations(range(D)):
        if lens is not None and any(lens[P[d]] != lens[d] for d in range(D)):
            continue
        if any(sgn(s[P[d]]) != sgn(s[d]) for d in range(D)):
            continue
        if any(sgn(s[d]) == 1 and s[P[d]] != s[d] for d in range(D)):
            continue
        if len({(code(s[P[d]]) - code(s[d])) % 3 for d in range(D) if sgn(s[d]) == -1}) > 1:
            continue
        out.append(P)
    return out


dist = Counter()
ok_f = True
ok_k = True
ok_u = True
cats = {}
for s in itertools.product(PERMS, repeat=3):
    net = cube_net(*s)
    total = sum(len(taus_for(net, pi, corder, cpar)) for pi in AUT)
    dist[total] += 1
    nP = len(P_of(s))
    if total != 24 * nP:
        ok_f = False
    if len(taus_for(net, tuple(range(8)), corder, cpar)) != 3:
        ok_k = False
    unif_ok = criterion(net, (tuple(range(8)), tuple([RHO] * 8)))
    if unif_ok != all(sgn(x) == 1 for x in s):
        ok_u = False
    odd = [d for d in range(3) if sgn(s[d]) == -1]
    ev = [d for d in range(3) if sgn(s[d]) == 1]
    k = len(odd)
    if k == 0:
        cat = ("k=0", len(set(s)))
    elif k == 3:
        cat = ("k=3", len({code(x) for x in s}))
    elif k == 1:
        cat = ("k=1", s[ev[0]] == s[ev[1]])
    else:
        cat = ("k=2", s[odd[0]] == s[odd[1]])
    cats.setdefault(cat, []).append(nP)
check("216 cube couplings: orders 24, 48, 72, 144 occur 114, 90, 6, 6 times",
      dist, Counter({24: 114, 48: 90, 72: 6, 144: 6}))
check("216 cube couplings: |G| = 24 |P(s)| in every case", ok_f)
check("216 cube couplings: |G_0| = 3 in every case", ok_k)
check("216 cube couplings: the uniform rotation is a symmetry iff all three labels are rotations", ok_u)
table = {cat: (len(v), sorted(set(v))) for cat, v in cats.items()}
check("counting table of Theorem D (number of couplings, |P(s)|) for all ten rows", table,
      {("k=0", 1): (3, [6]), ("k=0", 2): (18, [2]), ("k=0", 3): (6, [1]),
       ("k=3", 1): (3, [6]), ("k=3", 3): (6, [3]), ("k=3", 2): (18, [2]),
       ("k=1", True): (27, [2]), ("k=1", False): (54, [1]),
       ("k=2", True): (27, [2]), ("k=2", False): (54, [1])})

# ---------------------------------------------------------------- Theorem C
print("# Theorem C: one label per direction on products of cycles")


def automorphisms(net):
    order_, par = bfs_order(net)
    V = net.V
    res = []
    img = [None] * V
    used = [False] * V
    pos = {v: k for k, v in enumerate(order_)}

    def rec(k):
        if k == V:
            res.append(tuple(img))
            return
        v = order_[k]
        cands = range(V) if k == 0 else net.nbr[img[par[v]]]
        prev = order_[:k]
        for w in cands:
            if used[w]:
                continue
            if all((w in net.adj[img[x]]) == (x in net.adj[v]) for x in prev):
                img[v] = w
                used[w] = True
                rec(k + 1)
                used[w] = False
                img[v] = None

    rec(0)
    return res


def convert(Ls, s):
    L2, s2 = [], []
    for L, sd in zip(Ls, s):
        if L == 4:
            L2 += [2, 2]
            s2 += [sd, sd]
        else:
            L2.append(L)
            s2.append(sd)
    return L2, s2


def formula_aut(Ls):
    L2, _ = convert(Ls, [ID] * len(Ls))
    size = 1
    for L in Ls:
        size *= L
    nP = sum(1 for P in itertools.permutations(range(len(L2))) if all(L2[P[d]] == L2[d] for d in range(len(L2))))
    return size * 2 ** sum(1 for L in L2 if L >= 3) * nP


def formula_G(Ls, s):
    L2, s2 = convert(Ls, s)
    size = 1
    for L in Ls:
        size *= L
    bal = all(sgn(s2[d]) == 1 or L2[d] % 2 == 0 for d in range(len(L2)))
    return size * 2 ** sum(1 for L in L2 if L >= 3) * len(P_of(s2, L2)) * (3 if bal else 1)


def explicit_G(Ls, s):
    """the maps (x -> eps P x + a, rho^{2 delta_P + b theta(x)}) of Theorem C, no length 4."""
    D = len(Ls)
    cells = list(itertools.product(*[range(L) for L in Ls]))
    idx = {x: k for k, x in enumerate(cells)}
    odd = [d for d in range(D) if sgn(s[d]) == -1]
    bal = all(Ls[d] % 2 == 0 for d in odd)
    out = set()
    for P in P_of(s, Ls):
        delta = (code(s[P[odd[0]]]) - code(s[odd[0]])) % 3 if odd else 0
        for eps in itertools.product(*[(1, -1) if L >= 3 else (1,) for L in Ls]):
            for a in cells:
                pi = []
                for x in cells:
                    y = list(a)
                    for d in range(D):
                        y[P[d]] = (y[P[d]] + eps[d] * x[d]) % Ls[P[d]]
                    pi.append(idx[tuple(y)])
                for b in (range(3) if bal else (0,)):
                    out.add((tuple(pi), tuple(ROT[(2 * delta + b * (-1) ** sum(x[d] for d in odd)) % 3]
                                              for x in cells)))
    return out


shapes = [(2,), (3,), (4,), (5,), (6,), (7,), (8,), (2, 2), (2, 3), (3, 3), (2, 4), (3, 4), (4, 4), (2, 5), (3, 5),
          (4, 5), (5, 5), (3, 6), (6, 6), (2, 2, 2), (2, 2, 3), (2, 3, 3), (2, 2, 4), (2, 3, 4)]
ok_a = True
ok_G = True
ok_E = True
ncoup = nexp = 0
trng = random.Random(4)
for Ls in shapes:
    net0, _ = torus(Ls, (ID,) * len(Ls))
    auts = automorphisms(net0)
    if len(auts) != formula_aut(Ls):
        ok_a = False
    allc = list(itertools.product(PERMS, repeat=len(Ls)))
    sample = allc if len(allc) <= 36 else trng.sample(allc, 8)
    for s in sample:
        net, _ = torus(Ls, s)
        o, p = bfs_order(net)
        got = {(pi, tt) for pi in auts for tt in taus_for(net, pi, o, p, starts=ROT)}
        ncoup += 1
        if len(got) != formula_G(Ls, s):
            ok_G = False
        if 4 not in Ls:
            nexp += 1
            if got != explicit_G(Ls, s):
                ok_E = False
check("%d tori with lengths 2..8, length-4 directions split into 2 + 2: the number of graph automorphisms is "
      "|Lambda| 2^q #P, P over the length-preserving permutations" % len(shapes), ok_a)
check("|G| = |Lambda| 2^q |P(s)| |G_0| on %d couplings of these tori (all for one or two directions, 8 random ones "
      "for three)" % ncoup, ok_G)
check("on the %d of these couplings without length 4, G is the explicit set of maps "
      "(x -> eps P x + a, rho^{2 delta_P + b theta(x)})" % nexp, ok_E)
# Gray map C_4 = K_2 x K_2
gray = (0, 1, 3, 2)
check("the Gray map 0,1,2,3 -> 00,01,11,10 is a graph isomorphism C_4 -> K_2 x K_2",
      all(bin(gray[a] ^ gray[(a + 1) % 4]).count("1") == 1 for a in range(4)) and len(set(gray)) == 4)

# ---------------------------------------------------------------- Theorem F
print("# Theorem F: time reversal turns the private digits the other way")
check("R^-1(u) xor D = R^-1(u xor M(D)) for all u, D, with M(D) = R(D) xor R(0)",
      all(RINV[u] ^ D == RINV[u ^ MT[D]] and MT[D] == RT[D] ^ RT[0] for u in range(64) for D in range(64)))
check("beta is an involution on one cell for every field E",
      all(beta_cell(E, beta_cell(E, h)) == h for E in range(8) for h in range(4096)))
okc = all(beta_cell(E, phi_inv_book(E, D, beta_cell(E, h))) == phi_flat(E, MT[D], h)
          for E in range(8) for D in range(64) for h in range(4096))
check("one cell: beta Phi_{E,D}^-1 beta = Phi^flat_{E,M(D)} for all 512 x 4096", okc)
okw = True
for trial in range(150):
    V = rng.randint(1, 7)
    und = {}
    for i in range(V):
        for j in range(i + 1, V):
            if rng.random() < 0.5:
                und[(i, j)] = (rng.choice(PERMS), rng.choice(PERMS))
    net = mknet(V, und)
    for _ in range(3):
        W = [rng.randrange(4096) for _ in range(V)]
        c = [rng.randrange(64) for _ in range(V)]
        if net.psi_inv(c, net.psi(c, W)) != W or net.beta(net.beta(W)) != W:
            okw = False
        if net.beta(net.psi_inv(c, net.beta(W))) != net.psi([MT[x] for x in c], W, rt=RINV):
            okw = False
for _ in range(200):
    W = [rng.randrange(4096) for _ in range(8)]
    c = [rng.randrange(64) for _ in range(8)]
    if book.psi_inv(c, book.psi(c, W)) != W or book.beta(book.psi_inv(c, book.beta(W))) != \
            book.psi([MT[x] for x in c], W, rt=RINV):
        okw = False
check("networks with asymmetric labels and the book cube: (38.54.2) inverts Psi_c, beta^2 = id, "
      "beta Psi_c^-1 beta = Psi^flat_{Mc} (sampled)", okw)
ok_rev = True
for h in range(4096):
    x, y = h, beta_cell(0, h)
    for t in range(40):
        if (x >> 3) & 7 != (y >> 3) & 7:
            ok_rev = False
        x = phi_inv_book(0, 0, x)
        y = phi_flat(0, 0, y)
check("free cell: n_{-t}(h) = n^flat_t(beta h) for all 4096 states and t = 0..39", ok_rev)

# ---------------------------------------------------------------- Theorem G
print("# Theorem G: reversing public histories, constant controls")


def upow(f, w, s):
    for _ in range(s % 3):
        w = f[w]
    return w


def Utab(e):
    return [RT[w ^ e] for w in range(64)]


def Uinvtab(e):
    out = [0] * 64
    for w in range(64):
        out[RT[w ^ e]] = w
    return out


# Lemma 4 on random small networks: direct search in the recurrence (5) versus criterion (6)
ok_l = True
outcomes = Counter()
tested = 0
for trial in range(70):
    V = rng.randint(1, 3)
    und = {}
    for i in range(V):
        for j in range(i + 1, V):
            if rng.random() < 0.7:
                und[(i, j)] = (rng.choice(PERMS), rng.choice(PERMS))
    net = mknet(V, und)
    c = [rng.randrange(64) for _ in range(V)]
    c2 = [rng.randrange(64) for _ in range(V)] if trial % 2 else list(c)
    if trial % 3 == 0:
        W = [rng.randrange(64) | (next(u for u in range(64) if RT[u ^ c[i]] == u) << 6) for i in range(V)]
    else:
        W = [rng.randrange(4096) for _ in range(V)]
    hist = [[(h >> 3) & 7 for h in W]]
    x = net.psi(c, W)
    while x != W and len(hist) < 3000:
        hist.append([(h >> 3) & 7 for h in x])
        x = net.psi(c, x)
    if x != W:
        continue
    tested += 1
    L = len(hist)
    rv = [hist[(-t) % L] for t in range(L)]
    for i in range(V):
        U1, U2 = Utab(c[i]), Utab(c2[i])
        U2i = Uinvtab(c2[i])
        ui = W[i] >> 6
        direct = any(all(rv[(t + 1) % L][i] == rv[(t - 1) % L][i] ^ FT[rv[t % L][i]][upow(U2, v, t)]
                         ^ net.E(rv[t % L], i) for t in range(3 * L)) for v in range(64))
        crit = any(all(FT[hist[s % L][i]][upow(U2i, v, s)] == FT[hist[s % L][i]][upow(U1, ui, s)]
                       for s in range(3 * L)) for v in range(64))
        outcomes[direct] += 1
        if direct != crit:
            ok_l = False
check("Lemma 4 on %d random worlds of 1-3 cells: direct search in (5) = criterion (6) "
      "(both outcomes occur: %s)" % (tested, outcomes[True] > 0 and outcomes[False] > 0), ok_l)
# the digits in the proof of Theorem G(2)
seq_window = {-1: 0, 0: 0, 1: 0, 2: 1}


def fpow(e, a, s):
    for _ in range(s % 3):
        a = r[a ^ e]
    return a


def gam(m, x):
    return (0, 1, x, 1 - x)[m]


sols = [(e, a) for e in range(4) for a in range(4)
        if all(gam(fpow(e, a, -s), x) == gam(fpow(0, 0, s), x) for s, x in seq_window.items())]
check("proof of G(2): the times -1..2 force the digit e = 3 of the control and the digit a = 2 of the word", sols, [(3, 2)])
check("with e = 3, a = 2 the condition (7) at a time t = 0 mod 3 holds iff x_t = 0",
      [gam(fpow(3, 2, 0), x) == gam(fpow(0, 0, 0), x) for x in (0, 1)], [True, False])
check("with e = 3, a = 2 the condition (7) holds at every time t = 1, 2 mod 3",
      all(gam(fpow(3, 2, -s), x) == gam(fpow(0, 0, s), x) for s in (1, 2) for x in (0, 1)))


def w0_hist(net, lo, hi):
    """public words of W_0 under c = 0 for ticks lo..hi."""
    out = {}
    W = [0] * net.V
    for t in range(0, hi + 1):
        out[t] = [(h >> 3) & 7 for h in W]
        W = net.psi([0] * net.V, W)
    W = [0] * net.V
    for t in range(0, lo - 1, -1):
        out[t] = [(h >> 3) & 7 for h in W]
        W = net.psi_inv([0] * net.V, W)
    return out


ok_v = True
ok_fail = True
for trial in range(40):
    V = rng.randint(1, 8)
    und = {}
    for i in range(V):
        for j in range(i + 1, V):
            if rng.random() < 0.4:
                und[(i, j)] = (rng.choice(PERMS), rng.choice(PERMS))
    net = mknet(V, und)
    hs = w0_hist(net, -3, 3)
    deg = [len(net.nbr[i]) for i in range(V)]
    for i in range(V):
        pred = {-3: 7 * (1 - deg[i] % 2), -2: 7, -1: 0, 0: 0, 1: 0, 2: 7, 3: 7 * (deg[i] % 2)}
        if any(hs[s][i] != v for s, v in pred.items()):
            ok_v = False
    for i in range(V):
        for e in range(64):
            Ui = Uinvtab(e)
            for v in range(64):
                seqv = (v, Ui[v], Ui[Ui[v]])
                if all(FT[hs[s][i]][seqv[s % 3]] == FT[hs[s][i]][upow(RT, 0, s)] for s in range(-3, 4)):
                    ok_fail = False
check("40 random networks: W_0 has public words 7[deg even], 7, 0, 0, 0, 7, 7[deg odd] at ticks -3..3", ok_v)
check("40 random networks: at every cell the criterion (6) fails for all 64 x 64 pairs (c''_i, u''_i)",
      ok_fail)
ok_07 = True
for trial in range(40):
    V = rng.randint(1, 8)
    und = {(i, j): (rng.choice(PERMS), rng.choice(PERMS)) for i in range(V) for j in range(i + 1, V)
           if rng.random() < 0.4}
    hs = w0_hist(mknet(V, und), -30, 30)
    if any(v not in (0, 7) for ns in hs.values() for v in ns):
        ok_07 = False
check("40 random networks: the history of W_0 uses only the public words 0 and 7, ticks -30..30", ok_07)
ok_reg = True
for V, edges in ((5, [(i, (i + 1) % 5) for i in range(5)]), (4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
                 (6, [(i, j) for i in range(3) for j in range(3, 6)]), (6, [(0, 1), (2, 3), (4, 5)])):
    und = {(min(e), max(e)): (rng.choice(PERMS), rng.choice(PERMS)) for e in edges}
    if any(len(set(ns)) != 1 for ns in w0_hist(mknet(V, und), -30, 30).values()):
        ok_reg = False
check("regular networks C_5, K_4, K_{3,3}, 3 K_2 with random labels: the history of W_0 is the same in every cell",
      ok_reg)
# cube W_0
hist = []
x = [0] * 8
while True:
    hist.append([(h >> 3) & 7 for h in x])
    x = book.psi([0] * 8, x)
    if x == [0] * 8:
        break
seq0 = [cfg[0] for cfg in hist]
check("book cube W_0: period 12, the same word in all cells, namely 0,0,7,7,0,0,7,7,7,0,7,0",
      (len(hist), all(len(set(cfg)) == 1 for cfg in hist), seq0), (12, True, [0, 0, 7, 7, 0, 0, 7, 7, 7, 0, 7, 0]))
Lw = len(hist)
rev_hist = [hist[(-t) % Lw] for t in range(Lw)]
ok_any = True
for e in range(64):
    U2 = Utab(e)
    for v in range(64):
        if all(rev_hist[(t + 1) % Lw][0] == rev_hist[(t - 1) % Lw][0] ^ FT[rev_hist[t % Lw][0]][upow(U2, v, t)]
               ^ book.E(rev_hist[t % Lw], 0) for t in range(3 * Lw)):
            ok_any = False
check("book cube W_0: the reversed history fails the recurrence at cell 0 for every constant c'' and u''", ok_any)


# relabellings with pi an automorphism and arbitrary tau, on networks that are not regular
def fails_everywhere(net, g, hs):
    pi, tau = g
    V = net.V
    gr = {t: relabel_pub(g, hs[-t]) for t in range(-4, 5)}   # (g r)_t, r_t = n_{-t}
    for k in range(V):
        found = False
        for e in range(64):
            U2 = Utab(e)
            for v in range(64):
                if all(gr[t + 1][k] == gr[t - 1][k] ^ FT[gr[t][k]][upow(U2, v, t)] ^ net.E(gr[t], k)
                       for t in range(-3, 4)):
                    found = True
                    break
            if found:
                break
        if found:
            return False
    return True


nonreg = [
    mknet(3, {(0, 1): (SIG, RHO), (1, 2): (S_YZ, ID)}),
    mknet(4, {(0, 1): (SIG, SIG), (0, 2): (RHO, RHO2), (0, 3): (S_YZ, SIG)}),
    mknet(4, {(0, 1): (RHO, SIG), (1, 2): (SIG, SIG), (2, 3): (ID, RHO)}),
    mknet(4, {(0, 1): (SIG, SIG), (1, 2): (S_YZ, S_YZ), (0, 2): (RHO, RHO), (2, 3): (SIG, RHO2)}),
]
ok_s2 = True
ntest = 0
srng = random.Random(9)
for net in nonreg:
    hs = w0_hist(net, -5, 5)
    auts = [pi for pi in itertools.permutations(range(net.V)) if is_aut(net, pi)]
    for pi in auts:
        for _ in range(3):
            tau = tuple(srng.choice(PERMS) for _ in range(net.V))
            ntest += 1
            if not fails_everywhere(net, (pi, tau), hs):
                ok_s2 = False
check("non-regular networks: after %d relabellings with pi an automorphism and arbitrary tau, the reversed "
      "W_0 history still fails at every cell for every constant control" % ntest, ok_s2)

# free cell paths
def path(h, D=0):
    seq, x = [], h
    while True:
        seq.append((x >> 3) & 7)
        x = phi(0, D, x)
        if x == h:
            return seq


p0 = path(0)
p1 = path(64)   # (p, n, u) = (0, 0, 1)
check("free cell: public path of (0,0,0) is 0,0,7,0,7,7,7,7,0 (period 9)", p0, [0, 0, 7, 0, 7, 7, 7, 7, 0])
check("free cell: public path of (0,0,1) is 0,1,7,1,6,7,6,6,0 (period 9)", p1, [0, 1, 7, 1, 6, 7, 6, 6, 0])

# ---------------------------------------------------------------- counts (computed only)
print("# Section 14: counts for the free cell (computed only)")


def cycles(D, rt=RT):
    seen = [False] * 4096
    out = []
    for h in range(4096):
        if seen[h]:
            continue
        seq, x = [], h
        while not seen[x]:
            seen[x] = True
            seq.append((x >> 3) & 7)
            x = phi(0, D, x, rt)
        out.append(tuple(seq))
    return out


def minper(s):
    L = len(s)
    for q in range(1, L + 1):
        if L % q == 0 and all(s[t] == s[t % q] for t in range(L)):
            return s[:q]


def neck(s):
    return min(s[i:] + s[:i] for i in range(len(s)))


def rev_count(D, sigma=ID):
    cyc = cycles(D)
    paths = {neck(minper(s)) for s in cyc}
    return sum(len(s) for s in cyc if neck(tuple(act3(sigma, x) for x in reversed(minper(s)))) in paths)


c415 = rev_count(0)
cnt2 = 0
with42 = 0
for h in range(4096):
    seq, x = [], h
    while True:
        seq.append(((x >> 3) & 7))
        x = phi(0, 0, x)
        if x == h:
            break
    L = len(seq)
    u0 = h >> 6
    good = any(all(FT[seq[s % L]][upow(RINV, v, s)] == FT[seq[s % L]][upow(RT, u0, s)] for s in range(3 * L))
               for v in range(64))
    cnt2 += good
    with42 += good and u0 == 42
check("computed: 415 states have a reversed public path that is a public path (two methods); 64 of them have u = 42",
      (c415, cnt2, with42), (415, 415, 64))
check("free cell: the reversed Phi-paths are exactly the Phi^flat-paths, up to the starting time",
      {neck(tuple(reversed(minper(s)))) for s in cycles(0)} == {neck(minper(s)) for s in cycles(0, RINV)})
U_all = set()
for D in range(64):
    for s in cycles(D):
        U_all.add(neck(minper(s)))
cyc0 = cycles(0)
c523 = sum(len(s) for s in cyc0 if neck(tuple(reversed(minper(s)))) in U_all)
check("computed: 523 states have a reversed path that is a path for some constant control; state 0 is not one",
      (c523, neck(tuple(reversed(p0))) in U_all), (523, False))
check("computed: composing with an axis rotation gives 415, with a transposition 175",
      [rev_count(0, sg) for sg in PERMS], [415 if sg in ROT else 175 for sg in PERMS])
counts = [rev_count(D) for D in range(64)]
check("computed: same constant control on both sides: count 415 at 0, maximum 934 only at 63, minimum 64 only at 21",
      (counts[0], max(counts), [D for D in range(64) if counts[D] == max(counts)], min(counts),
       [D for D in range(64) if counts[D] == min(counts)]), (415, 934, [63], 64, [21]))

# ---------------------------------------------------------------- Theorem H
print("# Theorem H: controls that vary in time")
ok_tv = True
for trial in range(20):
    V = rng.randint(1, 5)
    und = {}
    for i in range(V):
        for j in range(i + 1, V):
            if rng.random() < 0.5:
                und[(i, j)] = (rng.choice(PERMS), rng.choice(PERMS))
    net = mknet(V, und)
    Tn = 30
    nu = {t: [rng.randrange(8) for _ in range(V)] for t in range(-1, Tn + 2)}
    w = {}
    for t in range(0, Tn + 1):
        w[t] = []
        for i in range(V):
            tgt = nu[t + 1][i] ^ nu[t - 1][i] ^ net.E(nu[t], i)
            w[t].append(sum(((tgt >> k) & 1) << (2 * k) for k in range(3)))   # digit 0 or 1 per axis
    W = [nu[-1][i] | (nu[0][i] << 3) | (w[0][i] << 6) for i in range(V)]
    for t in range(0, Tn):
        if [(h >> 3) & 7 for h in W] != nu[t]:
            ok_tv = False
        ct = [RINV[w[t + 1][i]] ^ w[t][i] for i in range(V)]
        W = net.psi(ct, W)
check("any public sequence is a history under suitable time-varying controls (20 random networks, 30 ticks)", ok_tv)


def free_constraints(m, k, Lfun=lambda n: 0):
    """allowed digit-k values of the private word at each tick for public path m (periodic)."""
    N = len(m)
    out = []
    for t in range(N):
        n = m[t]
        tgt = m[(t + 1) % N] ^ m[(t - 1) % N] ^ Lfun(n)
        out.append({x for x in range(4) if gamma(x, bit(n, k + 1), bit(n, k + 2)) == bit(tgt, k)})
    return out


m1 = [p0[(-t) % 9] for t in range(9)]
m2 = [p1[(-t) % 9] for t in range(9)]
check("reversed paths m1 = 0,0,7,7,7,7,0,7,0 and m2 = 0,0,6,6,7,6,1,7,1; both use only 0,1,6,7, fixed by (1 2)",
      (m1, m2, set(m1) | set(m2), all(act3((0, 2, 1), v) == v for v in (0, 1, 6, 7))),
      ([0, 0, 7, 7, 7, 7, 0, 7, 0], [0, 0, 6, 6, 7, 6, 1, 7, 1], {0, 1, 6, 7}, True))
A1, A2 = free_constraints(m1, 0), free_constraints(m2, 0)
check("digit-0 constraints at ticks 0, 1, 3: {0,2},{1,3},{0,3} for m1 and {1,3},{0,2},{1,2} for m2",
      ([A1[t] for t in (0, 1, 3)], [A2[t] for t in (0, 1, 3)]),
      ([{0, 2}, {1, 3}, {0, 3}], [{1, 3}, {0, 2}, {1, 2}]))
# exhaustive over digit k of both words and of the controls at ticks 0, 1, 2, for every tau in S_3
ok_sig = True
for sg in PERMS:
    s1 = [act3(sg, v) for v in m1]
    s2 = [act3(sg, v) for v in m2]
    blocked = False
    for k in range(3):
        B1, B2 = free_constraints(s1, k), free_constraints(s2, k)
        sol = False
        for a0, b0, e0, e1, e2 in itertools.product(range(4), repeat=5):
            a, b = [a0], [b0]
            for e in (e0, e1, e2):
                a.append(r[a[-1] ^ e])
                b.append(r[b[-1] ^ e])
            if all(a[t] in B1[t] and b[t] in B2[t] for t in range(4)):
                sol = True
                break
        if not sol:
            blocked = True
    if not blocked:
        ok_sig = False
check("free cell: for every tau in S_3 some axis admits no digits of T(W), T(W') at the times 0..3 and of the "
      "controls at the times 0..2",
      ok_sig)


def L_of(S):
    def f(n):
        o = 0
        for s in S:
            o ^= act3(s, n)
        return o
    return f


def obstructed(Lfun, h2):
    def step(st):
        p, n, u = st
        return (n, p ^ FT[n][u] ^ Lfun(n), RT[u])

    def pth(st):
        seq, x = [], st
        while True:
            seq.append(x[1])
            x = step(x)
            if x == st:
                return seq
    P1, P2 = pth((0, 0, 0)), pth(h2)
    q1 = [P1[(-t) % len(P1)] for t in range(len(P1))]
    q2 = [P2[(-t) % len(P2)] for t in range(len(P2))]
    T_ = len(q1) * len(q2) * 3
    for k in range(3):
        B1, B2 = free_constraints(q1, k, Lfun), free_constraints(q2, k, Lfun)
        surv = set(range(4))
        for t in range(T_):
            sums = {a ^ b for a in B1[t % len(q1)] for b in B2[t % len(q2)]}
            x = surv
            surv = set()
            for d in x:
                dd = d
                for _ in range(t % 3):
                    dd = mu[dd]
                if dd in sums:
                    surv.add(d)
            if not surv:
                return True
    return False


partner = Counter()
for size in range(7):
    for S in itertools.combinations(PERMS, size):
        Lf = L_of(S)
        partner["(0,0,1)" if obstructed(Lf, (0, 0, 1)) else "(0,0,2)" if obstructed(Lf, (0, 0, 2)) else "none"] += 1
check("Theorem H(3): all 64 sets S of labels are obstructed, 62 with W' = (0,0,1), 2 with W' = (0,0,2)",
      partner, Counter({"(0,0,1)": 62, "(0,0,2)": 2}))
ok_un = True
for Ls in ((2,), (3,), (4,), (2, 2), (2, 3), (2, 4), (3, 5), (2, 2, 2), (2, 2, 3), (2, 3, 4)):
    for _ in range(4):
        s = tuple(trng.choice(PERMS) for _ in Ls)
        net, _cells = torus(Ls, s)
        Lf = L_of([s[d] for d in range(len(Ls)) if Ls[d] == 2])
        for h in (0, 64, 128):
            W = [h] * net.V
            st = (h & 7, (h >> 3) & 7, h >> 6)
            for t in range(30):
                if set(W) != {st[0] | (st[1] << 3) | (st[2] << 6)}:
                    ok_un = False
                W = net.psi([0] * net.V, W)
                st = (st[1], st[0] ^ FT[st[1]][st[2]] ^ Lf(st[1]), RT[st[2]])
check("uniform worlds on 10 product networks evolve as one cell whose field is the sum of s_d n over the "
      "directions of length 2 (40 couplings, 30 ticks)", ok_un)
Lbook = L_of((S_XY, S_YZ, RHO_L))
check("book cube: a uniform public word n gives the field (n_0+n_1+n_2, n_2, n_2) at every cell",
      all(Lbook(n) == ((bit(n, 0) ^ bit(n, 1) ^ bit(n, 2)) | (bit(n, 2) << 1) | (bit(n, 2) << 2))
          and all(book.E([n] * 8, i) == Lbook(n) for i in range(8)) for n in range(8)))


def cube_uniform(h, lo, hi):
    out = {}
    W = [h] * 8
    for t in range(0, hi + 1):
        out[t] = [(x >> 3) & 7 for x in W]
        W = book.psi([0] * 8, W)
    W = [h] * 8
    for t in range(0, lo - 1, -1):
        out[t] = [(x >> 3) & 7 for x in W]
        W = book.psi_inv([0] * 8, W)
    return [out[t][0] if len(set(out[t])) == 1 else None for t in range(lo, hi + 1)]


q1, q2 = cube_uniform(0, -5, 1), cube_uniform(64, -5, 1)
check("book cube: ticks -5..1 of the uniform worlds (0,0,0) and (0,0,1) read 7,7,0,7,0,0,0 and 7,7,0,6,0,0,1",
      (q1, q2), ([7, 7, 0, 7, 0, 0, 0], [7, 7, 0, 6, 0, 0, 1]))


def allowed0(q, t):
    """digit-0 values that the reversed cube path needs at tick t; q lists ticks -5..1 of the path."""
    m = {-u: q[u + 5] for u in range(-5, 2)}
    tgt = m[t + 1] ^ m[t - 1] ^ Lbook(m[t])
    return {x for x in range(4) if gamma(x, bit(m[t], 1), bit(m[t], 2)) == bit(tgt, 0)}


check("book cube: digit-0 constraints at ticks 0, 1, 4: {0,2},{1,3},{0,3} and {1,3},{0,2},{0,3}",
      ([allowed0(q1, t) for t in (0, 1, 4)], [allowed0(q2, t) for t in (0, 1, 4)]),
      ([{0, 2}, {1, 3}, {0, 3}], [{1, 3}, {0, 2}, {0, 3}]))
dif = [d for d in range(4)
       if d in {a ^ b for a in allowed0(q1, 0) for b in allowed0(q2, 0)}
       and mu[d] in {a ^ b for a in allowed0(q1, 1) for b in allowed0(q2, 1)}
       and mu[d] in {a ^ b for a in allowed0(q1, 4) for b in allowed0(q2, 4)}]
check("book cube: no digit difference d meets the constraints on d, mu(d), mu(d) at ticks 0, 1, 4", dif, [])

print("%d checks, %d failures" % (N_CHECKS, N_FAILS))
sys.exit(1 if N_FAILS else 0)
