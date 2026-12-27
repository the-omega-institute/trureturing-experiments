#!/usr/bin/env python3
"""Second reader: an independent certificate of the window of Theorem 1 of the note tribonacci-pair-block-bulk-gaps.md.
No transfer matrix, no cone, no hyperbolicity.  Only bounded truncations with *untruncated rows* and a partition of unity.

Lemma (localization).  H = H_x(rho), 0<rho<=1/2, ||H|| <= sup_j (t_{j-1}+t_j) <= 1+rho^2 (Schur test; neighbouring bonds are only
AA, AB, BA, AC, CA).  Suppose ||(H-E)psi|| >= g ||psi|| for every psi supported on L consecutive sites.  Then for every phi in
l^2(Z):  ||(H-E)phi|| >= (g - pi (1+rho^2)/(L+1)) ||phi||.
Proof.  chi(i) = sin(pi i/(L+1)) for 0<=i<=L+1, 0 elsewhere; chi_k(j) = chi(j-k); S = sum_i chi(i)^2.  sum_k ||chi_k phi||^2 =
S ||phi||^2 and (H-E)chi_k phi = chi_k (H-E)phi + [H,chi_k]phi.  With D^2 = sum_i (chi(i+1)-chi(i))^2 = 4 sin^2(pi/(2(L+1))) S,
Cauchy-Schwarz in k gives sum_k |([H,chi_k]phi)_j|^2 <= D^2 (t_{j-1}|phi_{j-1}| + t_j|phi_{j+1}|)^2, hence
sum_k ||[H,chi_k]phi||^2 <= D^2 (1+rho^2)^2 ||phi||^2.  Minkowski in l^2(k,j):
g sqrt(S)||phi|| <= sqrt(S)||(H-E)phi|| + D(1+rho^2)||phi||, and D/sqrt(S) = 2 sin(pi/(2(L+1))) <= pi/(L+1).

Every L consecutive sites of a word of X use L+1 consecutive bonds; with L = min_a |sigma^n(a)| these lie in sigma^n(Y)sigma^n(X) for one of
the five adjacencies YX.  So g is obtained from five matrices A = P(H-E)^2P on the inner sites of sigma^n(YX) (pentadiagonal; the rows
are not truncated, so there is no chain-end state).  A - g^2 I > 0 is certified by symmetric elimination in fixed point integers.

Elimination, rounded down in the Loewner order (unit u = 2^-P).  The matrix with entries rounded down differs from A - g^2 by less
than 5u in norm (at most five entries per row, each error < u); so 5u is subtracted from the diagonal.  Let [[p,q],[q,s]] be a lower
bound for the Schur complement on sites (j,j+1).  Eliminating site j (p>0) gives on sites (j+1,j+2)
[[s-q^2/p, b-qc/p],[b-qc/p, a-c^2/p]].  Floor divisions change each entry by an amount in [0,u), an error matrix of norm < 2u; so 2u
is subtracted from the diagonal and the result is again a lower bound (Schur complements are monotone).  All p>0 and the last
2x2 block positive definite  ==>  A - g^2 I > 0.

Interpolation in rho: |rho-rho_k| <= h, rho,rho_k <= 1/2, |eta| <= 1/100, E = e(rho)+eta:
||(H(rho)-E)phi|| >= (g_k - pi(1+rho_k^2)/(L+1) - 2h - 1.557h - 1/100)||phi||, since |t_A(rho)-t_A(rho_k)| = (rho+rho_k)|rho-rho_k| <= h,
|t_B(rho)-t_B(rho_k)| <= h, t_C = 1, so ||H(rho)-H(rho_k)|| <= 2h.
"""
import sys, time, math
from fractions import Fraction as Fr
P = 100; Q = 1 << P
PI_UP = Fr(314159265358979323847, 10**20)            # pi < 3.14159265358979323847
SUB = {'A': 'AB', 'B': 'AC', 'C': 'A'}
PAIRS = ('AA', 'AB', 'AC', 'BA', 'CA')
def fl(x): return (x.numerator*Q)//x.denominator       # floor of x*2^P

def word_blocks(n):
    W = {a: a for a in 'ABC'}
    for _ in range(n): W = {'A': W['A']+W['B'], 'B': W['A']+W['C'], 'C': W['A']}
    return W

def certified(word, rho, E, g):
    """True only if A - g^2 I > 0, i.e. ||(H-E)psi|| >= g||psi|| for psi on the inner sites 1..m-1 of the bonds word[0..m-1]"""
    t = {'A': rho*rho, 'B': rho, 'C': Fr(1)}
    diag = {x+y: fl(t[x]**2 + t[y]**2 + E*E - g*g) - 5 for x in 'ABC' for y in 'ABC'}
    off = {x: fl(-2*E*t[x]) for x in 'ABC'}
    tab = {x+y+z: (fl(t[x]*t[y]), off[y], diag[y+z]) for x in 'ABC' for y in 'ABC' for z in 'ABC'}
    m = len(word)
    p, q, s = diag[word[0:2]], off[word[1]], diag[word[1:3]]
    for j in range(1, m-2):                             # eliminate site j, bring in site j+2 (bonds word[j+1], word[j+2])
        if p <= 0: return False
        c, b, a = tab[word[j:j+3]]
        p, q, s = s - (q*q)//p - 2, b - (q*c)//p, a - (c*c)//p - 2
    return p > 0 and p*s - q*q > 0

def g_ok(rho, E, g, W): return all(certified(W[p[0]]+W[p[1]], rho, E, g) for p in PAIRS)
def e(r): return Fr(1556, 10000) - Fr(1557, 1000)*r

if __name__ == '__main__':
    t0 = time.time(); ok = True
    def report(name, cond, extra=''):
        global ok
        ok &= bool(cond); print(('PASS ' if cond else 'FAIL ') + name + (' ' + extra if extra else ''), flush=True)
    # the elimination agrees with a dense exact computation on small words (exact determinants by Fraction elimination)
    def dense_pd(word, rho, E, g):
        t = {'A': rho*rho, 'B': rho, 'C': Fr(1)}; m = len(word); N = m-1
        T = [[Fr(0)]*N for _ in range(m+1)]
        for j in range(1, m):
            T[j][j-1] = -E; T[j-1][j-1] = t[word[j-1]]; T[j+1][j-1] = t[word[j]]
        A = [[sum(T[r][i]*T[r][k] for r in range(m+1)) - (g*g if i == k else 0) for k in range(N)] for i in range(N)]
        for i in range(N):
            if A[i][i] <= 0: return False
            for k in range(i+1, N):
                f = A[k][i]/A[i][i]
                if f:
                    for l in range(i, N): A[k][l] -= f*A[i][l]
        return True
    small = word_blocks(4); bad = 0; seen = set()
    for p in PAIRS:
        w = small[p[0]]+small[p[1]]
        for k in range(0, 60):
            rho = Fr(47, 100)+Fr(3*(k % 7), 700); E = Fr(-70, 100)+Fr(k, 400); g = Fr(1+3*(k % 11), 1000)
            r1, r2 = certified(w, rho, E, g), dense_pd(w, rho, E, g); bad += r1 != r2; seen.add(r2)
    report('fixed-point elimination agrees with exact dense elimination on 300 small cases (both answers occur)', bad == 0 and seen == {True, False})
    n = 15; W = word_blocks(n); L = min(len(w) for w in W.values())
    fac = set()
    for p in PAIRS:
        w = W[p[0]]+W[p[1]]
        for i in range(len(w)-L): fac.add(w[i:i+L+1])
    report('the five words contain %d distinct factors of length %d (complexity of the Tribonacci word: 2m+1 = %d)' % (len(fac), L+1, 2*(L+1)+1), len(fac) == 2*(L+1)+1)
    del fac
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 110
    h = Fr(3, 100)/(2*N); worst = Fr(0); done = True
    for k in range(N):
        rho = Fr(47, 100) + h*(2*k+1)
        need = PI_UP*(1+rho*rho)/(L+1) + Fr(1, 100) + (2+Fr(1557, 1000))*h
        g = Fr(math.floor(need*10**8)+1, 10**8)                          # g > need, exact comparison
        good = g > need and g_ok(rho, e(rho), g, W)
        done &= good; worst = max(worst, g)
        if not good: print('   cell', k, 'rho', float(rho), 'g', float(g), 'NOT certified', flush=True)
        if k % 10 == 9: print('   ... %d/%d cells, %.0f s' % (k+1, N, time.time()-t0), flush=True)
    report('cells [rho_k-h, rho_k+h] cover [0.47,0.5]', Fr(47, 100)+2*N*h == Fr(1, 2))
    report('every rho in [0.47,0.5], every |E-e(rho)| <= 1/100: no spectrum (n=%d, L=%d, %d cells, largest g used %.8f)' % (n, L, N, float(worst)), done)
    r = Fr(1, 2)
    report('control: rho=1/2, centre e(1/2), g = 0.01126 (just above the distance to the spectrum) must fail', not g_ok(r, e(r), Fr(1126, 100000), W))
    report('        while g = 0.01125 passes', g_ok(r, e(r), Fr(1125, 100000), W))
    report('control: rho=1/2, E = -0.6116452 (inside the claimed bracket of the upper edge), g = 1/100000 must fail', not g_ok(r, Fr(-6116452, 10**7), Fr(1, 10**5), W))
    report('control: rho=1/2, E = -0.6341578 (inside the claimed bracket of the lower edge), g = 1/100000 must fail', not g_ok(r, Fr(-6341578, 10**7), Fr(1, 10**5), W))
    print('time %.0f s' % (time.time()-t0))
    print('RESULT: ' + ('window certified' if ok else 'NOT certified'))
