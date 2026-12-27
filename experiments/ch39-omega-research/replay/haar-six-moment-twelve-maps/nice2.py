"""The five R rows of N+ in nice form (exact identities), and all 16 rows with common factors N removed.
U0 = R00 Z02 + R21 Z10, U1 = R01 Z12 + R22 Z20 (index pair 02);  V1 = R10 Z02 + R22 Z21, V2 = R11 Z12 + R20 Z01 (pair 12)."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, 'lib144'))
from nice import *
# R q entries times 2N^2:  w' = 2 n0 n1 -> nn01,  -2 n0 n2 -> -nn02, 2 n1 n2 -> nn12
nn02, nn12 = r[0]*r[2], r[1]*r[2]          # 2 N^2 n0 n2, 2 N^2 n1 n2
R0, R1, R2 = M[0], M[1], M[2]
# (R1) (p-q)(U0 + V2) - p U1 + q V1 = 4 lam Om n2 (n1 - n0)
NICE['R1'] = row(Z02=(p - q)*R0[0] + q*R1[0], Z10=(p - q)*R2[1], Z12=(p - q)*R1[1] - p*R0[1], Z01=(p - q)*R2[0],
                 Z20=-p*R2[2], Z21=q*R2[2], lam=2*Omt*(nn12 - nn02))
# (R2) p (U0 + V1) - q (U1 + V2) = 0
NICE['R2'] = row(Z02=p*(R0[0] + R1[0]), Z10=p*R2[1], Z21=p*R2[2], Z12=-q*(R0[1] + R1[1]), Z20=-q*R2[2], Z01=-q*R2[0])
# (R3) Lam4 row 02 - 12
c4 = lambda i, j: (N2 - s[i][j])*M[i][j]
NICE['R3'] = row(Z02=c4(0, 0) - c4(1, 0), Z12=c4(0, 1) - c4(1, 1), Z10=c4(2, 1), Z20=c4(2, 2), Z01=-c4(2, 0), Z21=-c4(2, 2),
                 lam=2*(nn12*(N2*N2 - Mt[1]*Mt[2]) - nn02*(N2*N2 - Mt[0]*Mt[2])))
# (R4) Lam2/4 row 02 - 12;  Lam2[i,p]/4 = R_{i'p''} R_{i''p'}
P1, P2 = X.P1, X.P2
L2q = lambda i, j: M[P1[i]][P2[j]]*M[P2[i]][P1[j]]
Rq = [[nn01, Mt[0] - N2, -nn02], [Mt[1] - N2, nn01, -nn12], [nn12, nn02, N2 - Mt[2]]]     # N^2 R_(g hbar)
Lq = lambda i, j: Rq[P1[i]][P2[j]]*Rq[P2[i]][P1[j]]
NICE['R4'] = row(Z02=N*(L2q(0, 0) - L2q(1, 0)), Z12=N*(L2q(0, 1) - L2q(1, 1)), Z10=N*L2q(2, 1), Z20=N*L2q(2, 2), Z01=-N*L2q(2, 0),
                 Z21=-N*L2q(2, 2), lam=N2*(Lq(0, 2) + Lq(2, 0) - Lq(1, 2) - Lq(2, 1)))
# (R5) antisymmetric part: ((B-C) Z)_02 - ((B-C) Z)_20 + ((B-C) Z)_12 - ((B-C) Z)_21, divided by 2;  (B - C) = 2u(s_i'p - s_i''p - s_ip' + s_ip'')
bc = lambda i, j: M[i][j]*(s[P1[i]][j] - s[P2[i]][j] - s[i][P1[j]] + s[i][P2[j]])
sq = [[Rq[i][j]*Rq[i][j] for j in range(3)] for i in range(3)]
bq = lambda i, j: Rq[i][j]*(sq[P1[i]][j] - sq[P2[i]][j] - sq[i][P1[j]] + sq[i][P2[j]])
NICE['R5'] = row(Z02=bc(0, 0) + bc(1, 0), Z12=bc(0, 1) + bc(1, 1), Z10=-bc(2, 1), Z20=-bc(2, 2), Z01=-bc(2, 0), Z21=-bc(2, 2),
                 lam=bq(0, 2) - bq(2, 0) + bq(1, 2) - bq(2, 1))
SRC.update({
    # E1_02 - E2_12 (and transposes) : 120 * ; E2_02 - E1_12
    'R1': add([(15, 'RM1'), (15, 'RM2')], scale(S_('R'), -2)),
    'R2': add([(-15, 'RM1'), (-15, 'RM2')], scale(S_('R'), -2)),
    'R3': [(-1, 'R4')], 'R4': [(1, 'R2')], 'R5': [(1, 'RM1'), (-1, 'RM2')]})
ORDER = ['i', 'ii', 'iii', 'iv', 'v', 'vi', 'vii', 'vi+viii', 'A-S', 'A-4', 'A-2', 'R1', 'R2', 'R3', 'R4', 'R5']
def reduced(rw):
    """divide a row by the largest power N^k dividing all Z entries, with N^(k) also dividing the psi entry."""
    rw = list(rw); k = 0
    while True:
        qs = []
        for e in rw:
            q_, r_ = divmod(e, N)
            if r_ != 0: return rw, k
            qs.append(q_)
        rw = qs; k += 1
RED = {k: reduced(NICE[k]) for k in ORDER}
if __name__ == '__main__':
    print('16 functionals invariant under A and independent:', check_functionals(st.Stratum(5).A))
    for k in ORDER:
        res = proportional(comb(*SRC[k]), NICE[k])
        print('%-8s' % k, 'cz, cl =', res, ' ratio', None if res is None or res[1] is None else res[1]/res[0],
              ' N-power removed', RED[k][1], ' degrees', sorted({e.total_degree() for e in RED[k][0][:6] if e != 0}), RED[k][0][6].total_degree() if RED[k][0][6] != 0 else None)
    # the 16 combinations are linearly independent (constant invertible change of rows)
    keys = list(FUN); C = [[0]*16 for _ in ORDER]
    for i, k in enumerate(ORDER):
        for w_, f_ in SRC[k]: C[i][keys.index(f_)] += w_
    print('rank of the 16 x 16 constant change of rows:', fmpq_mat([[fmpq(x) for x in rw] for rw in C]).rank())
