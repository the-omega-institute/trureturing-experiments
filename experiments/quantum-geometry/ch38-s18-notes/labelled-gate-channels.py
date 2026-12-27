"""Exact checks for labelled-gate-channels.md.

Run:  python3 experiments/quantum-geometry/ch38-s18-notes/labelled-gate-channels.py
"""

from fractions import Fraction as F
from itertools import product
from math import sqrt

from notes_common import SIGNS, UNITS, check, close, conj, finish, qmul, rotation

R = {s: rotation(UNITS[s]) for s in SIGNS}          # right trigram rotations, columns are the images of i, j, k
E1, E3 = (1, 0, 0), (0, 0, 1)


def apply(m, v):
    return tuple(sum(m[r][c]*v[c] for c in range(3)) for r in range(3))


def axis_line(v):
    return next(k for k in range(3) if v[k])


# --- section 1: the fibre of one Hopf axis -------------------------------------------------------------------------------
I = (0, 1, 0, 0)
keeps = 0
for (a1, b1), (a2, b2) in product(product(SIGNS, SIGNS), repeat=2):
    b = qmul(UNITS[b2], UNITS[b1])                    # q -> a2 a1 q conj(b1) conj(b2)
    w = qmul(qmul(conj(b), I), b)
    keeps += w in (I, (0, -1, 0, 0))
check("2048 of the 4096 ordered pairs of gates keep the fibres of h_i", keeps == 2048)
check("one gate never keeps them", all(qmul(qmul(conj(UNITS[s]), I), UNITS[s]) not in (I, (0, -1, 0, 0)) for s in SIGNS))
outs = {qmul(UNITS[a], conj(UNITS[b])) for a in SIGNS for b in SIGNS}
check("q = 1: the 64 gates give 23 signed outputs, 12 up to sign",
      len(outs) == 23 and len({max(o, tuple(-x for x in o)) for o in outs}) == 12)
probe = [qmul(qmul(UNITS[a], (1, 2, 4, 8)), conj(UNITS[b])) for a in SIGNS for b in SIGNS]
check("the probe (1, 2, 4, 8)/sqrt 85 gives 64 outputs with the least squared distance 7/85", len(set(probe)) == 64
      and min(sum((x - y)**2 for x, y in zip(u, v)) for n, u in enumerate(probe) for v in probe[n + 1:])/85 == F(7, 85))


def hopf(q):
    return qmul(qmul(q, I), conj(q))


ok = True
for (a1, b1), (a2, b2) in product(product(SIGNS, SIGNS), repeat=2):
    a, b = qmul(UNITS[a2], UNITS[a1]), qmul(UNITS[b2], UNITS[b1])
    if qmul(qmul(conj(b), I), b) not in (I, (0, -1, 0, 0)):
        x, y = hopf(qmul(a, conj(b))), hopf(qmul(qmul(a, I), conj(b)))
        ok = ok and x == tuple(-c for c in y) and x[0] == 0
check("for the other 2048 pairs the inputs 1 and i are sent to antipodal readings", ok)
images = {s: apply(R[s], E1) for s in SIGNS}
check("R_s i is s3 j if s1 s2 s3 = 1 and -s2 k otherwise", all(
    images[s] == ((0, s[2], 0) if s[0]*s[1]*s[2] == 1 else (0, 0, -s[1])) for s in SIGNS))
law = [[F(0)]*3 for _ in range(3)]
for start in range(3):
    for s in SIGNS:
        law[start][axis_line(apply(R[s], [int(k == start) for k in range(3)]))] += F(1, 8)
two = [sum(F(1, 2)*law[j][k] for j in (1, 2)) for k in range(3)]
ok = True
for s in SIGNS:                                      # reference lifts q and q i: relative quaternion b i conj(b) = +-e_J
    rel = qmul(qmul(UNITS[s], I), conj(UNITS[s]))
    line = axis_line(rel[1:])
    v = (F(2, 7), F(-3, 7), F(6, 7))
    ok = ok and abs(rel[1 + line]) == 1 and apply(R[s], v)[line]**2 == v[0]**2
check("every word sends i to some +-e_J, and then (P v)_J^2 = v_i^2", ok)
check("one trigram: lines (0, 1/2, 1/2), two trigrams: (1/2, 1/4, 1/4)",
      all(law[j][k] == F(int(j != k), 2) for j in range(3) for k in range(3)) and two == [F(1, 2), F(1, 4), F(1, 4)])
check("guessing two steps on the line i succeeds with probability 3/4", F(1, 2)*1 + F(1, 2)*two[0] == F(3, 4))
ok = True
for n in range(0, 61):
    x = F(n, 60)
    one, deep = (1 - (1 - x)/2)/2, (1 - (1 + x)/4)/2      # click probabilities (1 - F)/2 of one singlet test
    ok = ok and F(1, 2) + abs(one - deep)/2 == F(1, 2) + abs(3*x - 1)/16
check("one singlet test: success 1/2 + |3x - 1|/16, which is 9/16 for x = 2/3", ok and F(1, 2) + abs(3*F(2, 3) - 1)/16 == F(9, 16))

# --- section 2: the labelled channels ------------------------------------------------------------------------------------------
LAM = F(4, 5)


def mean_rotation(f):
    return tuple(tuple(sum(F(f[s])*R[s][r][c] for s in SIGNS)/8 for c in range(3)) for r in range(3))


def calibration(f):
    """A, B, C, D for the conditional mean f(s) of the label, s = (x, y, z)."""
    def mean(g):
        return sum(F(f[s])*g(*s) for s in SIGNS)/8
    return (mean(lambda x, y, z: x*y + z), mean(lambda x, y, z: x*z - y), mean(lambda x, y, z: x*z + y),
            mean(lambda x, y, z: y*z - x))


SCORES = (lambda x, y, z: x*y + z, lambda x, y, z: x*z - y, lambda x, y, z: x*z + y, lambda x, y, z: y*z - x)


def two_columns(f, lam=LAM):
    """The images of i and k under Y = E[f R_s] (1 - lam) diag(1, 0, lam)."""
    m = mean_rotation(f)
    return [tuple((1 - lam)*m[r][0] for r in range(3)), tuple((1 - lam)*lam*m[r][2] for r in range(3))]


def largest(cols):
    """Largest singular value of the 3 x 2 matrix with these columns."""
    a = sum(x*x for x in cols[0])
    b = sum(x*y for x, y in zip(*cols))
    c = sum(y*y for y in cols[1])
    return sqrt((float(a + c) + sqrt(float((a - c)**2 + 4*b*b)))/2)


def from_calibration(cal, lam=LAM):
    a, b, c, d = cal
    return [(F(0), (1 - lam)/2*a, (1 - lam)/2*b), ((1 - lam)/2*lam*c, (1 - lam)/2*lam*d, F(0))]


DET = [dict(zip(SIGNS, v)) for v in product((-1, 1), repeat=8)]
check("without labels the eight right trigrams average every vector to 0", mean_rotation({s: 1 for s in SIGNS}) == ((0,)*3,)*3)
check("E[s1 R_s] = [i]x/2, the (j, k) entry of R_s is (s2 s3 - s1)/2",
      mean_rotation({s: s[0] for s in SIGNS}) == ((0, 0, 0), (0, 0, F(-1, 2)), (0, F(1, 2), 0))
      and all(R[s][1][2] == F(s[1]*s[2] - s[0], 2) for s in SIGNS))
check("the four scores are orthogonal on the eight trigrams with mean square 2",
      all(sum(g(*s)*h(*s) for s in SIGNS) == 16*(n == m) for n, g in enumerate(SCORES) for m, h in enumerate(SCORES)))
check("E[f R_s] Delta = (1 - lam)/2 (0, lam C; A, lam D; B, 0) for all 256 labels with values +-1",
      all(two_columns(f) == from_calibration(calibration(f)) for f in DET))
check("|A| + |C| <= 1 and |B| + |D| <= 1 for all of them",
      all(abs(a) + abs(c) <= 1 and abs(b) + abs(d) <= 1 for a, b, c, d in map(calibration, DET)))
ok = True
for a, b, c, d in ((F(1, 3), F(-1, 2), F(2, 3), F(1, 2)), (F(-3, 7), F(0), F(4, 7), F(-1)), (F(1, 2),)*4):
    f = {s: (a*s[2] + c*s[1]) if s[0]*s[1]*s[2] == 1 else (-b*s[1] - d*s[0]) for s in SIGNS}
    ok = ok and max(map(abs, f.values())) <= 1 and calibration(f) == (a, b, c, d)
check("the readers f = A z + C y (xyz = 1), f = -B y - D x (xyz = -1) realise the calibrations", ok)
# Pauli coefficients of diag(a, b, 0): (a + b, a - b, -a + b, -a - b)/4
SIGN = [(1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1)]
a, b = F(5, 7), F(-2, 7)
coef = [(a + b)/4, (a - b)/4, (-a + b)/4, (-a - b)/4]
check("diag(a, b, 0) is the signed sum of the four Pauli conjugations with total weight max(|a|, |b|)",
      [sum(c*s[k] for c, s in zip(coef, SIGN)) for k in range(4)] == [0, a, b, 0] and sum(map(abs, coef)) == max(abs(a), abs(b)))

v = F(3, 4)
flip = {s: v*s[0] for s in SIGNS}
check("flip law f = v s1: distance v lam (1 - lam)/2 = 3/50", largest(two_columns(flip)) == float(v*LAM*(1 - LAM)/2) and v*LAM*(1 - LAM)/2 == F(3, 50))
beta = min(v, 1 - v)
worst = {s: v*s[0] + beta*s[1]*s[2] for s in SIGNS}
low = LAM*(1 - LAM)*max(4*(1 + v)/2 - 3, 0)/2
close("f = v s1 + min(v, 1 - v) s2 s3 attains lam (1 - lam) max(4p - 3, 0)/2 = 1/25", largest(two_columns(worst)), float(low))
check("the bound is 1/25 for p = 7/8", low == F(1, 25))
check("p = 3/4: the reader f = (s1 + s2 s3)/2 makes the two routes equal",
      two_columns({s: F(s[0] + s[1]*s[2], 2) for s in SIGNS}) == [(0, 0, 0)]*2)
ok = True
for plus, minus in ((F(3, 4), F(1)), (F(1, 3), F(5, 6)), (F(1), F(1, 2)), (F(0), F(1, 5))):
    f = {s: s[0]*(2*(plus if s[0]*s[1]*s[2] == 1 else minus) - 1) for s in SIGNS}
    ok = ok and abs(largest(two_columns(f)) - float(LAM*(1 - LAM)*abs(minus - F(1, 2)))) < 1e-15
check("the reader f = x (2 p_+- - 1) has the distance lam (1 - lam) |p_- - 1/2|", ok)
vertices = []
for s0 in SIGNS:                                       # all flips of the label at one right trigram: E[f x] = 3/4
    vertices.append(largest(two_columns({s: s[0]*(-1 if s == s0 else 1) for s in SIGNS})))
close("largest distance for p = 7/8 over the 8 vertices", max(vertices), .1005192616, 1e-9)
d, lam = .25, .8
g = [[d*d, lam*d/2], [lam*d/2, lam*lam*(.25 + d*d)]]
close("it equals (1 - lam) sqrt(lambda_max(G))", max(vertices),
      (1 - lam)*sqrt((g[0][0] + g[1][1] + sqrt((g[0][0] - g[1][1])**2 + 4*g[0][1]**2))/2))
pm = {s: s[0]*(F(1) if s[0]*s[1]*s[2] == -1 else F(1, 2)) for s in SIGNS}
check("p_- = 1, p_+ = 3/4: distance lam (1 - lam)/2 = 2/25", largest(two_columns(pm)) == float(LAM*(1 - LAM)/2)
      and sum(1 + pm[s]*s[0] for s in SIGNS)/16 == F(7, 8))
ok = True
for f in DET:
    p_minus = sum(F(1 + f[s]*s[0], 2) for s in SIGNS if s[0]*s[1]*s[2] == -1)/4
    ok = ok and largest(two_columns(f)) >= float(LAM*(1 - LAM)*abs(p_minus - F(1, 2))) - 1e-15
check("for all 256 readers the distance is at least lam (1 - lam) |p_- - 1/2|", ok)
e = F(1, 2)
top = max(largest(from_calibration(c)) for c in product((e, -e), repeat=4))
close("calibrations known to |.| <= 1/2 hide at most", top, .0793300, 1e-6)
gain = (1 - .8)/2*sqrt(1 + .64 + sqrt((1 - .64)**2 + .64))
close("the gain for e <= 1/4 is", gain, .1586590208, 1e-9)
close("and it is attained at e = 1/4", largest(from_calibration((F(1, 4),)*4)), gain/4)
k = LAM/(1 + LAM)
check("after the queries B, D, A - lam C the reader A = lam/(1 + lam), C = 1/(1 + lam) hides 2/45",
      largest(from_calibration((k, 0, 1/(1 + LAM), 0))) == float((1 - LAM)/2*k) and (1 - LAM)/2*k == F(2, 45)
      and k - LAM/(1 + LAM) == 0)

# --- section 3: one or two recorded bits, two copies ------------------------------------------------------------------------------
best, gram, grams = 0, True, set()
for f in DET:
    m = mean_rotation(f)
    A, B = [8*m[r][0] for r in range(3)], [8*m[r][2] for r in range(3)]
    a, b, c = sum(x*x for x in A), sum(x*y for x, y in zip(A, B)), sum(y*y for y in B)
    gram = gram and 32 - a >= 0 and (32 - a)*(32 - c) >= b*b
    grams.add((a, b, c))
    best = max(best, largest(two_columns(f)))
check("one bit: the Gram matrices of (sum f R_s i, sum f R_s k) are at most 32 I", gram)
check("one bit: the 256 labels give 17 different Gram matrices", len(grams) == 17)
ok = True
for x, z in ((1, 0), (0, 1), (3, 4), (2, -5)):
    w = (x, 0, z)
    m = [[sum(F(apply(R[s], w)[r]*apply(R[s], w)[c]) for s in SIGNS)/8 for c in range(3)] for r in range(3)]
    ok = ok and m == [[F(z*z, 2), 0, 0], [0, F(x*x + z*z, 2), 0], [0, 0, F(x*x, 2)]]
check("E[(R_s w)(R_s w)^T] = diag(z^2, x^2 + z^2, x^2)/2 for w = (x, 0, z)", ok)
total = F(0)
for r in ((0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
    block = [sum((1 - LAM)*apply(R[s], E1)[c] for s in SIGNS if apply(R[s], E1) == r)/8 for c in range(3)]
    total += F(1, 20) if sum(x*x for x in block) == F(1, 400) else F(-100)   # each block has the length 1/20
check("two bits: the four signed directions of R_s i give polarisation differences adding up to 1 - lam = 1/5", total == F(1, 5))
close("one bit: the best label reaches (1 - lam)/sqrt 2", best, (1 - .8)/sqrt(2))
X, Z = [[0, 0, 0, -1], [0, 0, 1, 0], [0, 1, 0, 0], [-1, 0, 0, 0]], [[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, 1]]
S = [[X[r][c] + Z[r][c] for c in range(4)] for r in range(4)]  # sigma_y (x) sigma_y + sigma_z (x) sigma_z


def mul(p, q):
    return [[sum(p[r][k]*q[k][c] for k in range(4)) for c in range(4)] for r in range(4)]


check("sigma_y sigma_y + sigma_z sigma_z has the eigenvalues 2, 0, 0, -2",
      mul(mul(S, S), S) == [[4*x for x in row] for row in S] and sum(mul(S, S)[r][r] for r in range(4)) == 8
      and sum(S[r][r] for r in range(4)) == 0)
q = F(3, 5)
check("two copies: success 1/2 + q (1 - lam^2)/8 = 527/1000 for q = 3/5", F(1, 2) + q*(1 - LAM**2)/8 == F(527, 1000)
      and (1 + q/2)/4 + (1 - q*LAM**2/2)/4 == F(1, 2) + q*(1 - LAM**2)/8)
check("the states differ by q (1 - lam^2)(s_y s_y + s_z s_z)/8, trace norm q (1 - lam^2)/2",
      q*(1 - LAM**2)/8*4 == q*(1 - LAM**2)/2 and F(1, 2) + q*(1 - LAM**2)/2/4 == F(527, 1000))
finish()
