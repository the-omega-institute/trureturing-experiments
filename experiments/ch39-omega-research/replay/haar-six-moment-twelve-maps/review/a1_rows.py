"""The printed rows of section 2 of the note against the definition of D(g,h).
For every printed row there must be a constant functional phi on the 27 numbers with phi A = phi (or -phi) that gives exactly the printed entries."""
from rows190 import *
R = Report(); F5 = five(G)
W = [[lift(x) for x in Lz(G, unit(p, l), F5)] for p, l in OFF]        # 6 columns of 2 N^3 L_g
psi = [lift(x) for x in Lz(mul(G, conj(sigma(G))), ID3)]              # 2 N^6 psi(g hbar)
def Aact(vec):
    S = {}
    for (nm, i, j), x in zip(ROWID, vec): S[(nm, i, j)] = x
    for nm in ('S2', 'S3', 'S4'):
        for i in range(3):
            for j in range(i): S[(nm, i, j)] = S[(nm, j, i)]
    pi, sg = (1, 0, 2), (1, 1, -1); return [S[(nm, pi[i], pi[j])]*(sg[i]*sg[j]*(-1 if nm == 'M' else 1)) for nm, i, j in ROWID]
m6 = {m: k for k, m in enumerate(MONO6)}
def vec6(entries):
    v = [0]*(6*84)
    for c, e in enumerate(entries):
        for m, x in pdict(e).items(): v[84*c + m6[m]] = x
    return v
B = fmpz_mat([vec6([W[c][r] for c in range(6)]) for r in range(27)])
R('the 27 numbers L_g(Z), as linear forms in Z with polynomial coefficients, are linearly independent', B.rank() == 27)
BT = fmpq_mat(B); GR = (BT*BT.transpose()).inv()
def functional(entries):
    """the unique phi with phi . W = entries, or None"""
    v = fmpq_mat(fmpz_mat([vec6(entries)])); ph = v*BT.transpose()*GR
    return [ph[0, r] for r in range(27)] if ph*BT == v else None
At = [Aact([int(i == j) for i in range(27)]) for j in range(27)]     # At[j] = A e_j
Amat = fmpq_mat(27, 27, [fmpq(At[j][i]) for i in range(27) for j in range(27)])
PR = printed_plus(); PH = {}; ok = okA = okl = True; kap = set()
for k, v in PR.items():
    ph = functional(v[:6])
    if ph is None: ok = False; print('row', k, 'is not a constant combination'); continue
    PH[k] = ph; f = fmpq_mat(1, 27, ph); okA = okA and f*Amat == f
    den = 1
    for x in ph: den = den*int(x.q)//math.gcd(den, int(x.q))
    lhs = sum((psi[r]*int(ph[r]*den) for r in range(27) if ph[r] != 0), PZ)        # den * phi psi^
    if v[6] == 0: okl = okl and lhs == 0; continue
    mm = next(iter(pdict(v[6]))); kq = Fraction(pdict(lhs).get(mm, 0), pdict(v[6])[mm]*den); kap.add(kq); okl = okl and lhs*kq.denominator == v[6]*(kq.numerator*den)
R('each of the 16 printed rows of N_p is phi_k applied to (N^3 L_g, psi) with a constant phi_k', ok)
R('phi_k A = phi_k', okA); R('the lambda entries match with one common positive factor', okl and len(kap) == 1 and min(kap) > 0, kap)
R('the 16 phi_k are linearly independent, and the A = +1 space has dimension 16', fmpq_mat([[x for x in PH[k]] for k in PH]).rank() == 16 and (Amat + fmpq_mat([[fmpq(int(i == j)) for j in range(27)] for i in range(27)])).rank() == 16)
RP, RM = rows_plus(), rows_minus()
R('division by N in rows iv, vii, A-2, R4 is exact; no printed row was altered otherwise', set(RP) == set(PR))
FM = fmpq_mat([[fmpq(f.get(r, 0)) for r in range(27)] for f, _ in FMINUS.values()])
R('11 functionals of N_m: phi A = -phi, independent; the divisions by the stated factors are exact', FM*Amat == FM*fmpq(-1) and FM.rank() == 11 and len(RM) == 11)
KROWS = ['i', 'ii', 'iii', 'iv', 'v', 'vi', 'vii', 'vi+viii']
R('zero pattern: K rows have no Z02, Z12; A rows only Z02, Z12, lambda; d_alpha, dm, km have no Z02, Z12', all(RP[k][1] == 0 and RP[k][3] == 0 for k in KROWS) and all(RP[k][c] == 0 for k in ('A-S', 'A-4', 'A-2') for c in (0, 2, 4, 5)) and all(RM[k][1] == 0 and RM[k][3] == 0 for k in ('d2', 'd3', 'd4', 'dm', 'km')))
# rank D = rank N_p + rank N_m at random integer points, D built from its definition
import random
rnd = random.Random(5); ok = True
for _ in range(25):
    g = tuple(rnd.randint(-6, 6) for _ in range(4))
    if not any(g): continue
    h = sigma(g); D = [list(r) for r in zip(*([Lz(g, unit(p, l)) for p, l in OFF] + [Lz(h, unit(p, l)) for p, l in OFF] + [Lz(mul(g, conj(h)), ID3)]))]
    rp = fmpz_mat([[int(subst(e, g)) for e in RP[k]] for k in RP]).rank(); rm = fmpz_mat([[int(subst(e, g)) for e in RM[k]] for k in RM]).rank()
    ok = ok and fmpz_mat(D).rank() == rp + rm
R('rank D = rank N_p + rank N_m at 25 random small rays', ok)
# section 1 identities
M = Mmat(G); s = [[x*x for x in r] for r in M]; p, q = s[0][0] - s[2][2], s[1][1] - s[2][2]; a, b, c, d = G
Pi = (a**2 - b**2)*(a**2 - c**2)*(b**2 - d**2)*(c**2 - d**2); Th = (b**2 - c**2)*(a**2 - d**2); Phi = a*b - a*c + b*d + c*d
R('N^4 pq = 16 Pi, N^2 (p - q) = 4 Theta, R20 + R21 = 2 Phi / N', p*q == 16*Pi and p - q == 4*Th and M[2][0] + M[2][1] == 2*Phi)
Rs = Mmat(mul(G, conj(sigma(G)))); t = [M[i][0] + M[i][1] for i in range(3)]; H = matmul([[t[i]*t[k] - (NN*NN if i == k else 0) for k in range(3)] for i in range(3)], P)
R('R_(g hbar) = (2 n n^T - 1) P', all(lift(Rs[i][j]) == lift(H[i][j]) for i in range(3) for j in range(3)))
R.end()
