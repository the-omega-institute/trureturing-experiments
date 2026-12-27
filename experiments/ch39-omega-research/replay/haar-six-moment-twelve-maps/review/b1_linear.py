"""Step 9.1 of the reviewed note: averaging, the 27 sextic forms, the relation L_g(Z_g) + L_h(Z_h) + p(g,h) psi = 0, formula (1.1).
All identities are polynomial identities in g = (a,b,c,d), checked with python-flint; nothing is imported from the reviewed program."""
import random
from q190 import *
R = Report()
# ---- sigma: conjugation by e = i + j
q = G; s1 = mul(mul(E, q), conj(E))
R('sigma(q) = e q ebar / |e|^2 with e = i + j', all(lift(x) == 2*y for x, y in zip(s1, sigma(q))))
C8 = fmpz_mpoly_ctx.get(tuple('x%d' % i for i in range(8)), 'degrevlex'); y8 = C8.gens(); u, v = y8[:4], y8[4:]
R('sigma(x y) = sigma(x) sigma(y), sigma(xbar) = conj sigma(x), sigma sigma = 1, |sigma x|^2 = |x|^2 (identities in 8 variables)',
  tuple(sigma(mul(u, v))) == tuple(mul(sigma(u), sigma(v))) and all(a == b for a, b in zip(sigma(conj(u)), conj(sigma(u)))) and tuple(sigma(sigma(u))) == tuple(u) and norm(sigma(u)) == norm(u))
R('sigma permutes the eight labels and the twelve Hurwitz rays; it swaps g and h = sigma(g)', {canon(sigma(c)) for c in U} == {canon(c) for c in U} and {canon(sigma(c)) for c in U + V} == {canon(c) for c in U + V})
R('Hurwitz rays are closed under x ybar', {canon(mul(x, conj(y))) for x in U + V for y in U + V} == {canon(c) for c in U + V})
Pq = Mmat(E); R('R_e = P', Pq == [[2*x for x in r] for r in P])
Ms = Mmat(sigma(G)); PMP = matmul(matmul(P, Mmat(G)), P); R('R_(sigma q) = P R_q P', all(lift(Ms[i][j]) == lift(PMP[i][j]) for i in range(3) for j in range(3)))
# ---- origin of L_q: the blocks of the action on harmonic polynomials
rho = rho_scaled(); F5 = five(G); n = NN
ok = all(rho[(1, 1)][i][p] == lift(Mmat(G)[i][p]) for i in range(3) for p in range(3))
ok = ok and all(F5[0][i][p] == 4*(rho[(2, 2)][i][p]*n - rho[(1, 1)][i][p]*n*n) for i in range(3) for p in range(3))          # 2N^3 * 2(rho22 - rho11), rho22 raw * N^2, rho11 raw * N
R('Lambda_2 = 2 (rho_22 - rho_11)', ok)
R('Lambda_3 = 2 (rho_33 - rho_11)', all(F5[1][i][p] == 2*rho[(3, 3)][i][p] - 4*rho[(1, 1)][i][p]*n*n for i in range(3) for p in range(3)))
R('Lambda_4 = 2 (rho_44 - rho_11)', all(F5[2][i][p] == 2*rho[(4, 4)][i][p] - 4*rho[(1, 1)][i][p]*n*n for i in range(3) for p in range(3)))
R('B = (4/15) rho_34, C = 4 rho_43 (unnormalised basis)', all(15*F5[3][i][p] == 4*rho[(3, 4)][i][p] for i in range(3) for p in range(3)) and all(F5[4][i][p] == 4*rho[(4, 3)][i][p] for i in range(3) for p in range(3)))
# ---- the 27 forms psi_r(q) = 2|q|^6 [L_q(1)]_r
psi = [lift(x) for x in Lz(G, ID3, F5)]
R('psi_r are sextic forms, not all zero', all(x == 0 or (x.total_degree() == 6 and len({sum(m) for m in pdict(x)}) == 1) for x in psi) and any(x != 0 for x in psi))
R('psi_r vanish at the 12 Hurwitz rays', all(x == 0 for c in U + V for x in Lz(c, ID3)))
R('psi_r have mean zero on the sphere', all(haar(x) == 0 for x in psi))
R('psi_r(qbar) = psi_r(q)', [lift(x) for x in Lz(conj(G), ID3)] == psi)
ok = True
for c in U:
    l = [lift(x) for x in Lz(mul(G, conj(c)), ID3)]; r = [lift(x) for x in Lz(G, transpose(Rint(c)), F5)]
    ok = ok and all(x == 64*y for x, y in zip(l, r))                                                    # |g cbar|^6 = 64 N^3, so both sides are 2 |g cbar|^6 L
R('psi(g cbar) = L_g(R_c^T) for the eight labels', ok)
R('psi(q sigma(q)bar) and the other mixed address: psi(h gbar) = psi(g hbar)', [lift(x) for x in Lz(mul(sigma(G), conj(G)), ID3)] == [lift(x) for x in Lz(mul(G, conj(sigma(G))), ID3)])
# ---- (1.1):  A acts by S -> P S P on the three symmetric blocks and by M -> - P M P on the last block
def Aact(vec):
    S = {}; out = []
    for (nm, i, j), x in zip(ROWID, vec): S[(nm, i, j)] = x; 
    for nm in ('S2', 'S3', 'S4'):
        for i in range(3):
            for j in range(i): S[(nm, i, j)] = S[(nm, j, i)]
    pi, sg = (1, 0, 2), (1, 1, -1)
    for nm, i, j in ROWID: out.append(S[(nm, pi[i], pi[j])]*(sg[i]*sg[j]*(-1 if nm == 'M' else 1)))
    return out
F5s = five(sigma(G)); ok = True
for p_, l_ in OFF:
    Z = unit(p_, l_); PZP = matmul(matmul(P, Z), P)
    ok = ok and [lift(x) for x in Lz(sigma(G), PZP, F5s)] == [lift(x) for x in Aact(Lz(G, Z, F5))]
R('(1.1): L_(sigma g)(P Z P) = A L_g(Z) with A: S -> P S P, M -> -P M P; A is an involution', ok and Aact(Aact(list(range(1, 28)))) == list(range(1, 28)))
ps = [lift(x) for x in Lz(mul(G, conj(sigma(G))), ID3)]; R('A psi(g hbar) = psi(g hbar)', [lift(x) for x in Aact(ps)] == ps)
# ---- the relation for an arbitrary (unsymmetric, signed) law: direct check with free weights.  Q-linear combination of the 84 equations.
# p on 100 ordered pairs; sum p(x,y) psi_r(x ybar)/|x ybar|^6 = int psi_r = 0.  Terms: U x U and (g,g),(h,h) vanish.  Symmetrised p: 2 [L_g(Z_g) + L_h(Z_h) + p(g,h) psi(g hbar)].
rnd = random.Random(190); ok = True
for _ in range(4):
    g = tuple(rnd.randint(-9, 9) for _ in range(4)); h = sigma(g); lab = U + [g, h]; m = 10
    p = [[Fraction(rnd.randint(-20, 20), rnd.randint(1, 9)) for _ in range(m)] for _ in range(m)]
    perm = [next(k for k, c in enumerate(U) if canon(c) == canon(sigma(x))) for x in U] + [9, 8]
    # total of psi over the raw law
    tot = [Fraction(0)]*27
    for i, x in enumerate(lab):
        for j, y in enumerate(lab):
            q_ = mul(x, conj(y)); w = p[i][j]/norm(q_)**3; tot = [t + w*z for t, z in zip(tot, Lz(q_, ID3))]
    pa = [[(p[i][j] + p[j][i] + p[perm[i]][perm[j]] + p[perm[j]][perm[i]])/4 for j in range(m)] for i in range(m)]
    tota = [Fraction(0)]*27
    for i, x in enumerate(lab):
        for j, y in enumerate(lab):
            q_ = mul(x, conj(y)); w = pa[i][j]/norm(q_)**3; tota = [t + w*z for t, z in zip(tota, Lz(q_, ID3))]
    Zg = [[sum(pa[8][k]*Rint(U[k])[j][i] for k in range(8)) for j in range(3)] for i in range(3)]; Zh = [[sum(pa[9][k]*Rint(U[k])[j][i] for k in range(8)) for j in range(3)] for i in range(3)]
    ng = Fraction(norm(g)); L1 = [x/ng**3 for x in Lz(g, Zg)]; L2 = [x/ng**3 for x in Lz(h, Zh)]; L3 = [pa[8][9]*x/ng**6 for x in Lz(mul(g, conj(h)), ID3)]
    ok = ok and [2*(x + y + z) for x, y, z in zip(L1, L2, L3)] == tota and Zh == matmul(matmul(P, Zg), P) and all(Zg[i][i] == 0 for i in range(3))
    ok = ok and [x + y for x, y in zip(L1, Aact(L1))] == [x + y for x, y in zip(L1, L2)]
    # averaging over the group {1, transposition, sigma, both} is the projection of the raw relation on A = 1
    ok = ok and tota == [(x + y)/2 for x, y in zip(tot, Aact(tot))]
R('for random unsymmetric signed weights: sum p psi averaged = 2 [L_g(Z_g) + L_h(Z_h) + p(g,h) psi], Z_h = P Z_g P, and L_h(Z_h) = A L_g(Z_g)', ok)
R('total mass: |q|^6 has mean 1, so every law has sum p = 1 and averaging cannot give 0', haar(NN**3) == 1)
R.end()
