# Independent second-reader check for the upper-end inequality C1 of the native
# radial three-terminal reading. Written from the definitions only.
#  rays: 12 = 3 cosets x 4 labels; edge weight (2,1,0):
#        same ray 2, different coset 1, same coset and different ray 0
#  terminals 0,1,2 ; classes of the terminal ray triple:
#    p1 all same ray; p2 same coset, exactly two share a ray; q same coset, all different rays
#    p3 two share a ray, third in another coset; p5 two in one coset on different rays, third elsewhere
#    p6 three different cosets
import itertools, random, sys
from fractions import Fraction as Fr
ok = True
def need(c, msg):
    global ok
    if not c:
        ok = False; print("FAIL", msg)

def direct(n, edges):
    """unnormalised class weights by summing over all 12^n ray assignments"""
    w = [0]*6
    for rays in itertools.product(range(12), repeat=n):
        wt = 1
        for (u, v, m) in edges:
            if rays[u] == rays[v]: f = 2
            elif rays[u] // 4 != rays[v] // 4: f = 1
            else: f = 0
            if f == 0: wt = 0; break
            wt *= f ** m
        if wt == 0: continue
        A, B, C = rays[0], rays[1], rays[2]
        cs = {A // 4, B // 4, C // 4}; rs = {A, B, C}
        if len(cs) == 1:
            k = 0 if len(rs) == 1 else (1 if len(rs) == 2 else 2)
        elif len(cs) == 2:
            k = 3 if len(rs) == 2 else 4
        else: k = 5
        w[k] += wt
    return w  # p1,p2,q,p3,p5,p6 unnormalised

def patterns(n, edges):
    """colouring formula: sum over 3-colourings of 2^m(c) 4^k(c); returns
    dict of patterns a, b_xy, t, c_xy, g_xy, kappa (xy in 01,02,12)"""
    P = dict(a=0, b01=0, b02=0, b12=0, t=0, c01=0, c02=0, c12=0, g01=0, g02=0, g12=0, k=0)
    for col in itertools.product(range(3), repeat=n):
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        m = 0
        for (u, v, mult) in edges:
            if col[u] == col[v]:
                m += mult
                ru, rv = find(u), find(v)
                if ru != rv: par[ru] = rv
        k = len({find(x) for x in range(n)})
        wt = 2 ** m * 4 ** k
        cA, cB, cC = col[0], col[1], col[2]
        fA, fB, fC = find(0), find(1), find(2)
        if cA == cB == cC:
            if fA == fB == fC: P['a'] += wt
            elif fA == fB: P['b01'] += wt
            elif fA == fC: P['b02'] += wt
            elif fB == fC: P['b12'] += wt
            else: P['t'] += wt
        elif cA == cB: P['c01' if fA == fB else 'g01'] += wt
        elif cA == cC: P['c02' if fA == fC else 'g02'] += wt
        elif cB == cC: P['c12' if fB == fC else 'g12'] += wt
        else: P['k'] += wt
    return P

def classes_from_patterns(P):
    b = P['b01'] + P['b02'] + P['b12']; c = P['c01'] + P['c02'] + P['c12']; g = P['g01'] + P['g02'] + P['g12']
    return [P['a'] + Fr(b, 4) + Fr(P['t'], 16), Fr(3 * b, 4) + Fr(9 * P['t'], 16), Fr(3 * P['t'], 8),
            c + Fr(g, 4), Fr(3 * g, 4), Fr(P['k'])]

def C1(P):
    b = P['b01'] + P['b02'] + P['b12']; c = P['c01'] + P['c02'] + P['c12']; g = P['g01'] + P['g02'] + P['g12']
    return 24 * P['a'] + 30 * b - 12 * P['t'] + 2 * c + 5 * g - 9 * P['k']
def F1(P):
    g = P['g01'] + P['g02'] + P['g12']
    return 8 * P['a'] + g - 2 * P['t'] - 2 * P['k']
def F2(P):
    b = P['b01'] + P['b02'] + P['b12']; c = P['c01'] + P['c02'] + P['c12']; g = P['g01'] + P['g02'] + P['g12']
    return 2 * c + 2 * g - 4 * b - 6 * P['t'] - 3 * P['k']

def seven(P):
    """the seven families of inequalities; returns list of (name, value) that must be >= 0"""
    out = []
    pairs = ['01', '02', '12']
    b = P['b01'] + P['b02'] + P['b12']
    for xy in pairs:
        others = [p for p in pairs if p != xy]
        out.append(('I1' + xy, P['k'] - P['g' + xy]))
        out.append(('I2' + xy, 2 * P['c' + xy] + P['g' + xy] - P['k']))
        out.append(('J1' + xy, P['c' + xy] - 2 * P['b' + xy]))
        out.append(('J2' + xy, 4 * P['a'] + 2 * P['b' + xy] - P['c' + xy]))
        go = P['g' + others[0]] + P['g' + others[1]]
        out.append(('J3' + xy, 2 * P['t'] + P['g' + xy] + 4 * P['b' + xy] + 2 * P['c' + xy] - go))
        for xz in others:   # J4 for the pair xz, with xy the "other" pair role
            yz = [p for p in others if p != xz][0]
            out.append(('J4' + xz + '/' + xy, P['g' + xz] + P['g' + yz] + 2 * P['c' + xz] - 4 * P['b' + xz] - 2 * P['t'] - P['g' + xy]))
        out.append(('J5' + xy, 2 * P['t'] + P['g' + xy] + 2 * P['c' + xy] + 8 * P['a'] + 4 * b
                    - 2 * P['c' + others[0]] - 2 * P['c' + others[1]] - go))
    return out

random.seed(11410)
def rand_graph(n, pmax, mmax):
    edges = []
    for u in range(n):
        for v in range(u + 1, n):
            if random.random() < pmax:
                edges.append((u, v, random.randint(1, mmax)))
    return edges

# 1. colouring formula against direct enumeration over rays (n <= 5)
cnt = 0
for n in (3, 4, 5):
    for _ in range({3: 40, 4: 25, 5: 6}[n]):
        e = rand_graph(n, 0.6, 2)
        d = direct(n, e); p = classes_from_patterns(patterns(n, e))
        need([Fr(x) for x in d] == p, f"formula n={n} {e}")
        cnt += 1
print("1 colouring formula equals direct ray enumeration on", cnt, "multigraphs")

# 2. coefficient identity and the three equality laws
import math
def norm(P):
    Z = P['a'] + sum(P[k] for k in P if k != 'a')
    return Z
U = patterns(3, []); T = patterns(3, [(0, 1, 1), (0, 2, 1), (1, 2, 1)]); Sx = patterns(4, [(0, 3, 1), (1, 3, 1), (2, 3, 1)])
for name, P in (("U", U), ("S", Sx), ("T", T)):
    need(C1(P) == 0 and F1(P) == 0 and F2(P) == 0, "equality law " + name)
    cl = classes_from_patterns(P); Z = sum(cl)
    lhs = 24 * cl[0] + 32 * cl[1] + 2 * cl[3] + 6 * cl[4] - 84 * cl[2] - 9 * cl[5]
    need(lhs == C1(P), "class form " + name)
print("2 C1 = F1 = F2 = 0 on the empty graph, the star and the triangle; class form agrees")

# 3. seven inequalities, C1, F1, F2 and the two identities on random multigraphs
cnt = 0; mins = {}
for n in (3, 4, 5, 6, 7):
    for _ in range({3: 200, 4: 300, 5: 300, 6: 150, 7: 40}[n]):
        e = rand_graph(n, random.choice((0.3, 0.5, 0.8)), 3)
        P = patterns(n, e)
        b = P['b01'] + P['b02'] + P['b12']
        need(C1(P) == 3 * F1(P) + F2(P) + 34 * b, "split identity")
        for nm, v in seven(P):
            need(v >= 0, f"{nm} n={n} {e}")
        need(C1(P) >= 0, f"C1 n={n} {e}")
        need(F1(P) >= 0, f"F1 n={n} {e}"); need(F2(P) >= 0, f"F2 n={n} {e}")
        cnt += 1
print("3 seven inequality families, C1, F1, F2 nonnegative on", cnt, "random multigraphs with up to 7 vertices")

# 4. theorem A (added terminal edge) and theorem D (leaf terminal) as identities
cnt = 0
for n in (3, 4, 5, 6):
    for _ in range(60):
        e0 = [x for x in rand_graph(n, 0.6, 2) if not (x[0] == 0 and x[1] == 1)]
        P0 = patterns(n, e0); P = patterns(n, e0 + [(0, 1, 1)])
        I2 = lambda xy: 2 * P0['c' + xy] + P0['g' + xy] - P0['k']
        J2 = lambda xy: 4 * P0['a'] + 2 * P0['b' + xy] - P0['c' + xy]
        rhs = I2('01') + 4 * I2('02') + 4 * I2('12') + 6 * J2('02') + 6 * J2('12') + 60 * P0['b01'] + 15 * P0['t'] + 2 * P0['c01'] + P0['g02'] + P0['g12']
        need(C1(P) == rhs, "theorem A identity")
        cnt += 1
for n in (3, 4, 5, 6):
    for _ in range(60):
        # G0 on vertices 0..n-1 with terminals (u,B,C) = (0,1,2); G adds a new terminal A joined to u
        e0 = rand_graph(n, 0.6, 2)
        P0 = patterns(n, e0)
        # relabel: new graph vertices: A=0, B=1, C=2, u=3, others shifted
        mp = {0: 3, 1: 1, 2: 2}
        nxt = 4
        for v in range(3, n):
            mp[v] = nxt; nxt += 1
        e = [(mp[a], mp[b], m) for (a, b, m) in e0] + [(0, 3, 1)]
        P = patterns(n + 1, e)
        need(sum(P.values()) == 10 * sum(P0.values()), "Z(G) = 10 Z(G-A)")
        b0 = P0['b01'] + P0['b02'] + P0['b12']
        I1_BC = P0['k'] - P0['g12']
        I2_uB = 2 * P0['c01'] + P0['g01'] - P0['k']; I2_uC = 2 * P0['c02'] + P0['g02'] - P0['k']
        J5_BC = 2 * P0['t'] + P0['g12'] + 2 * P0['c12'] + 8 * P0['a'] + 4 * b0 - 2 * P0['c01'] - 2 * P0['c02'] - P0['g01'] - P0['g02']
        rhs = 13 * I1_BC + I2_uB + I2_uC + 4 * J5_BC + 22 * P0['b12'] + 34 * (P0['b01'] + P0['b02']) + 58 * P0['c12']
        need(C1(P) == 2 * rhs, "theorem D identity")
        cnt += 1
print("4 identities of the adjacent-terminal and leaf-terminal cases hold on", cnt, "random multigraphs")

# 5. every simple graph on at most 6 vertices
cnt = 0; tight = 0
for n in (3, 4, 5, 6):
    prs = [(u, v) for u in range(n) for v in range(u + 1, n)]
    for mask in range(1 << len(prs)):
        e = [(u, v, 1) for i, (u, v) in enumerate(prs) if mask >> i & 1]
        P = patterns(n, e)
        c1 = C1(P)
        need(c1 >= 0 and F1(P) >= 0 and F2(P) >= 0, f"simple n={n} mask={mask}")
        tight += (c1 == 0); cnt += 1
print("5 all", cnt, "labelled simple graphs on 3..6 vertices: C1, F1, F2 >= 0; C1 = 0 on", tight)
print("RESULT:", "all as stated" if ok else "FAILED")
sys.exit(0 if ok else 1)
