"""The 24 rays over Q(sqrt 2) with one column +-(1,1,0)/sqrt 2 (so kappa = perm R = 0) and an entry +-1 in row 2.
There the equations (9.2), (9.3) of the note ARE solvable, so the contradiction in section 9.2 comes only from the hypothesis rank N_p = 7 off the planes:
16 of them (entry +-1 at (2,0) or (2,1)) lie on the eight planes (section 9.5), 8 of them (entry (2,2)) on the lines b=c=0, a=d=0 (section 9.4).
Built directly from the rotation matrices, then tested with the full 84 equations, both types of h."""
import itertools
from r1_irrational import *
import r1_irrational as rr
from q190 import Mmat
Z2.D = 2; r = Z2(0, 1)
def quat(M2):
    """quaternion ray of the rotation M2/ (scale 2, entries in Z[sqrt2]): pick a nonzero column of the Bar-Itzhack matrix"""
    m = M2; T = [[2 + m[0][0] + m[1][1] + m[2][2], m[2][1] - m[1][2], m[0][2] - m[2][0], m[1][0] - m[0][1]],
                 [m[2][1] - m[1][2], 2 + m[0][0] - m[1][1] - m[2][2], m[0][1] + m[1][0], m[0][2] + m[2][0]],
                 [m[0][2] - m[2][0], m[0][1] + m[1][0], 2 - m[0][0] + m[1][1] - m[2][2], m[1][2] + m[2][1]],
                 [m[1][0] - m[0][1], m[0][2] + m[2][0], m[1][2] + m[2][1], 2 - m[0][0] - m[1][1] + m[2][2]]]
    return next(tuple(Z2(0) + x for x in row) for row in T if any(bool(Z2(0) + x) for x in row))
pts = []; ok = True
for c, k in itertools.permutations(range(3), 2):
    for s1, s2 in itertools.product((1, -1), repeat=2):
        o = 3 - c - k; cols = [None]*3; cols[c] = [r*s1, r*s1, Z2(0)]; cols[k] = [Z2(0), Z2(0), Z2(2*s2)]                     # times 2
        for s3 in (1, -1):
            cols[o] = [r*s3, r*(-s3), Z2(0)]; m = [[cols[j][i] for j in range(3)] for i in range(3)]
            det = m[0][0]*(m[1][1]*m[2][2] - m[1][2]*m[2][1]) - m[0][1]*(m[1][0]*m[2][2] - m[1][2]*m[2][0]) + m[0][2]*(m[1][0]*m[2][1] - m[1][1]*m[2][0])
            if det == 8:
                g = quat(m); n = g[0]*g[0] + g[1]*g[1] + g[2]*g[2] + g[3]*g[3]; M = Mmat(g); ok &= all((M[i][j] + Z2(0))*2 == n*m[i][j] for i in range(3) for j in range(3)); pts.append(g)
print('rays constructed:', len({rkey(g) for g in pts}), ' quaternion reproduces the matrix:', ok)
onpl = lambda g: any(not (g[i] - g[j]*s) for i, j in ((0, 1), (0, 2), (1, 3), (2, 3)) for s in (1, -1)); onln = lambda g: (not g[1] and not g[2]) or (not g[0] and not g[3]); print('on one of the eight planes:', sum(onpl(g) for g in pts), ' on b=c=0 or a=d=0:', sum(onln(g) for g in pts), 'of', len(pts))
ok &= len({rkey(g) for g in pts}) == 24 and all(onpl(g) != onln(g) for g in pts) and sum(onln(g) for g in pts) == 8; ok &= run('the 24 rays, full 84 equations', 2, pts); print('RESULT: as stated' if ok else 'RESULT: FAILED')
