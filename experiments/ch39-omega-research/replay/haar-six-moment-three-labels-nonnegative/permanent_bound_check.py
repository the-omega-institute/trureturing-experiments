"""Exact checks behind the statement
  'every nonnegative symmetric law with three added labels has a label y with per(y) <= sqrt(6)/2 - 1', per(q) = permanent of the rotation matrix of q.
Parts: 1 per as a sextic form (mean 0, value 1 on T, -1 on O minus T, invariant under T on both sides); 2 per(a b^-1) is the Gram matrix of unit vectors;
3 a ray carries weight <= 1/20; 4 the inequality for the threshold; 5 the statement on the exact law with an octahedral label, and controls that must fail.
Reads no file, writes no file."""
import itertools
from fractions import Fraction as Fr
from math import factorial
from quat import *
from flint import fmpq_mat, fmpz_mpoly_ctx, Ordering

OK = True
def report(name, cond, extra=''):
    global OK
    OK = OK and bool(cond); print(('ok   ' if cond else 'FAIL ') + name, extra, flush=True)
CTX = fmpz_mpoly_ctx.get(('w', 'x', 'y', 'z'), Ordering.lex); Q = CTX.gens()
def rot(q):
    """|q|^2 times the rotation matrix of v -> q v q^-1"""
    w, x, y, z = q
    return [[w*w+x*x-y*y-z*z, 2*(x*y-w*z), 2*(x*z+w*y)], [2*(x*y+w*z), w*w-x*x+y*y-z*z, 2*(y*z-w*x)], [2*(x*z-w*y), 2*(y*z+w*x), w*w-x*x-y*y+z*z]]
def permanent(M): return sum((M[0][s[0]]*M[1][s[1]]*M[2][s[2]] for s in itertools.permutations(range(3))), M[0][0]*0)
PER = permanent(rot(Q)); D = {tuple(map(int, m)): Fr(int(c)) for m, c in PER.to_dict().items()}
def per(q): return Fr(permanent(rot(q)))/norm(q)**3
HM = {m: moment(m) for m in MON84}

def part1():
    print('1. the form per')
    report('per is a sextic form, even in the real part (invariant under inversion)', all(sum(m) == 6 and m[0] % 2 == 0 for m in D))
    report('Haar mean of per is 0', sum(c*HM[m] for m, c in D.items()) == 0)
    report('per is harmonic', sum((PER.derivative(v).derivative(v) for v in 'wxyz'), PER*0) == 0)
    report('per = 1 on the 12 rays of T and -1 on the 12 rays of O minus T', all(per(t) == 1 for t in T) and all(per(t) == -1 for t in OT))
    good = True
    for t in [E[1], E[2], H]:
        for p in (mul(t, Q), mul(Q, t)): good &= PER.compose(*p) == PER*norm(t)**3
    report('per(t q) = per(q) = per(q t) for t = i, j, h (generators of T)', good)
    report('control: per(q o) = -per(q) for o = 1 + i', PER.compose(*mul(Q, (1, 1, 0, 0))) == -PER*8)

A3 = [(a, b, 3-a-b) for a in range(4) for b in range(4-a)]
def cubic(q):
    """coefficients of the cubic form xyz composed with the rotation of q; the Fischer product sum alpha! p_alpha q_alpha is invariant under rotations"""
    M = rot(q); n = norm(q); out = dict.fromkeys(A3, Fr(0))
    for i, j, k in itertools.product(range(3), repeat=3): a = tuple([i, j, k].count(v) for v in range(3)); out[a] += Fr(M[0][i]*M[1][j]*M[2][k])/n**3
    return out
def fischer(p, q): return sum(factorial(a[0])*factorial(a[1])*factorial(a[2])*p[a]*q[a] for a in A3)
SAMPLE = [(1, 2, 3, 4), (5, -1, 2, 7), (2, 0, 1, 1), (3, 1, 4, 1), (-2, 7, 1, 8), (1, 1, 2, 3), (6, 5, -3, 2)]
def part2():
    print('2. Gram matrix')
    V = [cubic(q) for q in SAMPLE]; report('per(a b^-1) = <v_a, v_b>, v_a = xyz composed with the rotation of a, on 7 x 7 sample pairs; |v_a| = 1', all(fischer(V[i], V[j]) == per(mul(SAMPLE[i], conj(SAMPLE[j]))) for i in range(7) for j in range(7)) and all(fischer(v, v) == 1 for v in V))
    f = cubic((1, 0, 0, 0)); report('v_u = xyz for the eight old labels', all(cubic(u) == f for u in OLD))

C20 = [(a, b, c, 3-a-b-c) for a in range(4) for b in range(4-a) for c in range(4-a-b)]
def part3():
    print('3. the bound 1/20 for the weight of a ray')
    G = fmpq_mat(20, 20, [fq(HM[tuple(i+j for i, j in zip(a, b))]) for a in C20 for b in C20]); I = G.inv(); good = True
    # K(z,z) is a form of degree 6 invariant under rotations of R^4, so it is a multiple of |z|^6; one value fixes it, further values are a control
    for z in [(1, 0, 0, 0), (1, 1, 1, 1), (1, 2, 3, 4), (5, -1, 2, 7)]:
        v = fmpq_mat(20, 1, [fq(x) for x in ev(z, C20)]); good &= (v.transpose()*I*v)[0, 0] == fq(20*norm(z)**3)
    report('the cubic forms on R^4 have dimension 20 and reproducing kernel K(z,z) = 20 |z|^6, so mu(z) K(z,z)^2 <= sum mu K(z,.)^2 = K(z,z) gives mu(z) <= 1/20', good and len(C20) == 20)

def lhs(c, k):
    """upper bound of the sum of (c - g_e) over the k crosses with g_e < c, for labels with per >= c >= 0"""
    return {1: 1+c-2*c*c, 2: 2*(1+c-2*c*c), 3: 3*c+Fr(3, 2)-Fr(9, 2)*c*c}[k]
def part4():
    print('4. threshold')
    # lhs(c,k) - 10 c is strictly decreasing for c >= 0 in all three cases, so its sign at one point decides
    c = Fr(22475, 100000); report('at c = 0.22475 all three cases contradict sum (c - g_e)_+ >= 10 c', all(lhs(c, k) < 10*c for k in (1, 2, 3)))
    c = Fr(22474, 100000); report('control: at c = 0.22474 the case of two crosses does not', lhs(c, 2) > 10*c)
    report('the root of 2 c^2 + 4 c - 1 is sqrt(6)/2 - 1: (c + 1)^2 = 3/2', all((lhs(c, 2)-10*c) == -4*((c+1)**2-Fr(3, 2)) for c in (Fr(0), Fr(1), Fr(1, 3))))

def part5():
    print('5. examples')
    g = (4, 3, 0, 0); ex = [(1, 1, 0, 0), mul(g, H), mul(conj(g), H)]; print('     per of the labels 1+i, gh, g^-1 h (g = 4+3i), which carry a nonnegative law:', [str(per(y)) for y in ex])
    report('the smallest of them is below the threshold', min(per(y) for y in ex) < Fr(22474, 100000))
    near = [(12, 1, 0, 0), (12, 0, 1, 0), (12, 0, 0, 1)]; n = [Fr(per(y)) for y in near]; print('     per of 12+i, 12+j, 12+k:', [str(x) for x in n]); report('a triple excluded by the bound exists (these three rays; unit labels near them are excluded too)', min(n) > Fr(22475, 100000))
    unit = [(143, 24, 0, 0), (143, 0, 24, 0), (143, 0, 0, 24)]; report('rational unit labels of this kind: (143 + 24 e)/145', all(norm(u) == 145**2 for u in unit) and min(per(u) for u in unit) > Fr(22475, 100000), str(min(per(u) for u in unit)))

if __name__ == '__main__':
    part1(); part2(); part3(); part4(); part5(); print('RESULT:', 'as stated' if OK else 'FAILED')
