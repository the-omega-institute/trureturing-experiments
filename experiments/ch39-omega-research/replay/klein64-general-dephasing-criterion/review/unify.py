#!/usr/bin/env python3
"""unify.py: the family of Theorem 8 (second half) refutes the rungs N_4 and S_5 by itself.

Hand estimate (remark after Theorem 8 in section 8 of the note): for R = 1 (+) R_B, R_B = u u^T / ct^2, one has L_k <= 1 along the orbit of R alone, so
   N_4(R) <= (1 + (576/625)/c)^(1/16) < c^(-1/16),   S_5(R) = s_4^(1/16) <= (1.0001/c)^(1/16),
and Lambda = (1.7e-5/c)^(1/13) is larger than both as soon as c <= 3.6e-26, i.e. for every n - 1 = 16/c^2 >= 1.24e52.
Here: exact values of the rungs and of the orbit for a few c = 4^-j (Lambda replaced by a rational just below it)."""
from fractions import Fraction as Fr
from cloud_exact import beat, common, sqrt_down, dec, root_enclosure, psd3
from losers_exact import orbit, C_ok, rho_ok


def nroot_down(x, k, digits):
    T = 10 ** digits
    lo, hi = 0, 1
    while Fr(hi, T) ** k <= x:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if Fr(mid, T) ** k <= x:
            lo = mid
        else:
            hi = mid
    return Fr(lo, T)


K0 = Fr(17, 10 ** 6)
# threshold: Lambda > (1.0001/c)^(1/16)  <=>  (K0/c)^16 > (1.0001/c)^13  <=>  c^3 < K0^16 / 1.0001^13
cstar3 = K0 ** 16 / Fr(10001, 10000) ** 13
print('c = 3.6e-26 satisfies c^3 < K0^16/1.0001^13:', Fr(36, 10 ** 27) ** 3 < cstar3, '; 3.7e-26 does not:', not Fr(37, 10 ** 27) ** 3 < cstar3)
print('16/c^2 at c = 3.6e-26: %.4g' % float(16 / Fr(36, 10 ** 27) ** 2))
for j in (30, 40, 42, 43, 44, 50, 60, 100):
    c, m = Fr(1, 4 ** j), 16 * 16 ** j
    Lam = nroot_down(K0 / c, 13, 30)
    p, g, q = Fr(7, 25), Fr(24, 25) / 2 ** j, c * sqrt_down(Lam, 30)
    b = 1 / (m * (c * c + (1 - c * c) / m))
    v2, vk = sqrt_down(Lam / 2, 40), sqrt_down(Lam / 2 * b, 2 * j + 60)
    ok = C_ok(m, p, q, g, c) and rho_ok(m, Lam, Fr(1), v2, vk, b, b) and b * (1 + (m - 1) * c * c) == 1
    st = common(Fr(0), Fr(1), Fr(0), Fr(0), Fr(0), b, b)
    C = common(p, q, g, c)
    for k in range(4):
        st = beat(m, C, st)
    s0, A, L, X, Z, Y, D, E = st
    n4 = max(Fr(L, s0) + m * g * g * Fr(D, s0), g * g * Fr(L, s0) + Fr(D, s0) * (1 + (m - 1) * c * c))
    s4 = Fr(D, s0) + (m - 1) * c * Fr(E, s0)
    s5 = max(Fr(1), s4)                                # S_5^16 = lambda_max(C o Q^4(R)) (Perron vector: uniform on the cloud)
    N4, S5 = root_enclosure(n4, 16), root_enclosure(s5, 16)
    res = orbit(m, C, common(Lam, Fr(1), v2, vk, Fr(0), b, b), 40)
    print('c = 4^-%-3d n-1 = %.3g: Lambda = %s, N_4(R) = %s, S_5(R) = %s, bound c^(-1/16) = %.6f; Lambda > N_4: %s, > S_5: %s; '
          'setup ok: %s; slot %d passes one half at beat %d'
          % (j, float(m), dec(Lam, 6), dec(N4, 6), dec(S5, 6), 4 ** (j / 16), n4 < Lam ** 16, s5 < Lam ** 16, ok, res[1], res[0]))
