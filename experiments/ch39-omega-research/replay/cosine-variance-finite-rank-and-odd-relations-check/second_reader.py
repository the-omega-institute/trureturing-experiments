# Second-reader check for the note on explicit estimators at positive finite relation rank,
# odd-sum relations and reading times.  Written from the statements only.
import itertools, math, random, sys
import mpmath as mp
import numpy as np
ok = True
def need(c, msg):
    global ok
    if not c:
        ok = False; print("FAIL", msg)
mp.mp.dps = 30
g = mp.zetazero(1).imag
M2, M4 = mp.mpf(247), mp.mpf(73653)
L = M4 - g**4

def params(K, theta, eta):
    a = mp.mpf(K) / (K + 1)
    lam = mp.sqrt((1 + theta) * eta / (4 * a * L))
    M = 1 / (4 * lam) + lam * g**4
    return a, lam, M, (M + g * g) / 2, (M - g * g) / 2

# 1. group weights of the commensurable case
for (nvec, omega, Q, K, eta) in [((1, 3), g, 7, 10, mp.mpf(10)**-7), ((3, 5), g / 3, 11, 4, mp.mpf(10)**-7),
                                 ((1, 2), g, 5, 6, mp.mpf(10)**-8), ((1, 3), g, 9, 1, mp.mpf(10)**-5)]:
    theta = mp.mpf(1) / K
    a, lam, M, alpha, beta = params(K, theta, eta)
    gam = [n * omega for n in nvec]
    B = [x * x - g * g for x in gam]
    need(Q > 2 * max(nvec), "Q size")
    need(eta <= a / (2 * (1 + theta)), "eta range")
    cond = beta * (1 - a) >= 2 * a * sum(B)
    nu = [a * (1 if r == 0 else 0) + (1 - a) / Q - (2 * a / (Q * beta)) * sum(B[i] * mp.cos(2 * mp.pi * r * nvec[i] / Q) for i in range(len(nvec))) for r in range(Q)]
    need(abs(sum(nu) - 1) < mp.mpf(10)**-25, "sum nu")
    if cond: need(min(nu) >= 0, "nu nonnegative under the stated condition")
    for i in range(len(nvec)):
        Wv = -sum(nu[r] * mp.cos(2 * mp.pi * r * nvec[i] / Q) for r in range(Q))
        need(abs(Wv + a * (1 - B[i] / beta)) < mp.mpf(10)**-22, "W on the block")
        need(abs(alpha + beta / a * Wv - gam[i]**2) < mp.mpf(10)**-18, "P = gamma^2 on the block")
    need(cond, "condition holds in the chosen examples")
print("1 group weights: sum 1, nonnegative, P(gamma) = gamma^2 on the block (4 parameter sets, 30 digits)")

# 2. end-to-end toy run with one free ordinate (double precision, direct sums)
K = 1; theta = 1.0; eta = 1e-5
a, lam, M, alpha, beta = [float(x) for x in params(K, mp.mpf(theta), mp.mpf(eta))]
gf = float(g); omega = gf; nvec = (1, 3); Q = 7
gp = float(mp.zetazero(2).imag)            # the free ordinate
B = [(n * omega)**2 - gf**2 for n in nvec]
nu = np.array([a * (r == 0) + (1 - a) / Q - (2 * a / (Q * beta)) * sum(B[i] * math.cos(2 * math.pi * r * nvec[i] / Q) for i in range(2)) for r in range(Q)])
need(nu.min() >= 0 and abs(nu.sum() - 1) < 1e-12, "toy nu")
phi = math.acos((min(gp * gp, M) - alpha) / beta)
eps1 = min(abs(m * gp - k * omega) for m in (1, 2) for k in range(0, 8))
h = 2 * math.pi / (Q * omega); N0 = 200000; N = Q * N0
s = K + 1
j = np.arange(1, N + 1, dtype=np.float64)
kern = lambda x: 1 + 2 * a * np.cos(x)      # Fejer kernel of order 1: k_0 = 1, k_1 = 1/2
Qj = kern(j * h * gp - phi - math.pi)
need(Qj.min() >= -1e-12, "kernel nonnegative")
w = np.empty(N)
for r in range(Q):
    idx = np.arange(r if r > 0 else Q, N + 1, Q) - 1
    w[idx] = -nu[r] * Qj[idx] / Qj[idx].sum()
need(abs(np.abs(w).sum() - 1) < 1e-9 and w.max() <= 1e-18, "weights: nonpositive, absolute sum 1")
Wf = lambda x: float((w * np.cos(j * h * x)).sum())
for i, n in enumerate(nvec):
    x = n * omega
    need(abs(alpha + beta / a * Wf(x) - x * x) < 1e-6 * beta, "toy: exact value on the block")
eps_star = s * omega / (2 * N0 * eps1)
need(abs(Wf(gp) - a * math.cos(phi)) <= 3 * eps_star, "toy: free ordinate within 3 eps*")
bad = 0
for x in np.linspace(0.3, 400.0, 201):
    if abs(Wf(float(x))) > 1 + 1e-9: bad += 1
need(bad == 0, "|W| <= 1 everywhere")
print("2 toy run (block {g, 3g}, one free ordinate, N = %d): block exact, free ordinate off by %.2e <= %.2e, |W| <= 1" % (N, abs(Wf(gp) - a * math.cos(phi)), 3 * eps_star))

# 3. the phase lemma: sup |cos(sum phi) - mean cos phi| = S_p for odd p, = 2 for even p
def S(p):
    f = lambda u: abs(math.cos(p * u) - math.cos(u))
    best = max(f(k * math.pi / 200000) for k in range(200001))
    return best
S3 = 8 / (3 * math.sqrt(3))
need(abs(S(3) - S3) < 1e-8, "S_3 closed form")
rng = np.random.default_rng(153)
for p in (3, 5, 7):
    Sp = S(p); worst = 0.0
    for _ in range(40):
        ph = rng.uniform(0, 2 * math.pi, size=(50000, p))
        v = np.abs(np.cos(ph.sum(axis=1)) - np.cos(ph).mean(axis=1))
        i = int(v.argmax()); x = ph[i].copy(); cur = float(v[i]); step = 0.3
        while step > 1e-7:                      # coordinate ascent from the best random point
            moved = False
            for c in range(p):
                for d in (step, -step):
                    y = x.copy(); y[c] += d
                    val = abs(math.cos(y.sum()) - np.cos(y).mean())
                    if val > cur + 1e-15: x, cur, moved = y, val, True
            if not moved: step /= 2
        worst = max(worst, cur)
    need(worst <= Sp + 1e-7, "phase lemma p=%d" % p)
    need(worst >= Sp - 1e-3, "phase lemma is attained p=%d" % p)
for p in (2, 4):
    need(abs(abs(math.cos(p * math.pi) - math.cos(math.pi)) - 2) < 1e-12, "even p")
print("3 phase lemma: random search with ascent never exceeds S_p (p = 3, 5, 7) and approaches it; S_3 = 8/(3 sqrt 3)")

# 4. variance identity and the p = 3 threshold
random.seed(153)
for _ in range(200):
    p = random.choice((3, 5))
    gc = random.uniform(30, 500); parts = [random.uniform(15, gc) for _ in range(p)]
    c = random.uniform(0, 0.2); gg = float(g)
    m1 = sum(parts) / p; m2 = sum(x * x for x in parts) / p
    Vmu = (1 - c) * gg**2 + c * gc**2 - ((1 - c) * gg + c * gc)**2
    Vnu = (1 - c) * gg**2 + c * m2 - ((1 - c) * gg + c * m1)**2
    D2 = (gc - m1) * (gc + m1 - 2 * gg); D1 = gc * gc - m2 - 2 * gg * (gc - m1)
    need(abs((Vmu - Vnu) - (c * D1 - c * c * D2)) < 1e-7 * (1 + abs(Vmu)), "variance identity")
    need(abs(D1 - (D2 - (m2 - m1 * m1))) < 1e-7 * (1 + abs(D2)), "D1, D2 relation")
thr = 1 - math.sqrt(S3 / 2)
need(abs(thr - 0.1226173) < 5e-8, "threshold")
disc = math.sqrt(16 - 24 * (1 - 3 * thr)); lo, hi = (4 - disc) / 12, (4 + disc) / 12
need(abs(lo - 0.257484) < 1e-6 and abs(hi - 0.409183) < 1e-6, "interval for 2a+b")
print("4 variance identity on 200 random parameter sets; threshold %.7f and interval (%.6f, %.6f)" % (thr, lo, hi))

# 5. sign completeness of a single primitive relation: criterion = odd coordinate sum
cnt = 0
for n in (2, 3, 4):
    for k in itertools.product(range(-3, 4), repeat=n):
        if 0 in k or math.gcd(*k) != 1: continue
        V = [x for x in itertools.product((0, 1), repeat=n) if sum(a_ * b_ for a_, b_ in zip(k, x)) % 2 == 0]
        Vs = set(V) | {tuple(1 - t for t in x) for x in V}
        complete = len(Vs) == 2 ** n
        need(complete == (sum(k) % 2 == 1), "parity criterion %s" % (k,))
        cnt += 1
print("5 parity criterion for one primitive relation checked on", cnt, "coefficient vectors")

# 6. the reading-time bound on actual ordinates (two rows of the table, eta = 1e-10, error 0.501 sqrt(L eta))
mp.mp.dps = 30
def bound(idx_c, idx_parts, eta, e_coeff):
    gc = mp.zetazero(idx_c).imag; parts = [mp.zetazero(i).imag for i in idx_parts]; p = len(parts)
    need(all(x <= gc for x in parts), "parts below the large ordinate")
    m1 = sum(parts) / p; m2 = sum(x * x for x in parts) / p
    delta = abs(gc - sum(parts))
    D2 = (gc - m1) * (gc + m1 - 2 * g); D1 = gc * gc - m2 - 2 * g * (gc - m1)
    E = e_coeff * mp.sqrt(L * eta)
    need(D1 > 0 and D1 * D1 > 8 * E * D2, "discriminant")
    cE = (D1 - mp.sqrt(D1 * D1 - 8 * E * D2)) / (2 * D2)
    ca = L / (gc**4 - g**4)
    need(cE < ca <= D1 / (2 * D2), "c_E < c_a <= D1/(2 D2)")
    need(gc >= 23, "gamma_c >= 23")
    Sp = mp.mpf(8) / (3 * mp.sqrt(3))
    return (2 * eta / cE - Sp) / delta, delta
T3, d3 = bound(3486, (775, 852, 1168), mp.mpf(10)**-10, mp.mpf('0.501'))
T1, d1 = bound(3499, (933, 933, 933), mp.mpf(10)**-10, mp.mpf('0.501'))
print("6 reading-time bounds: triple T >= %s (delta %s); pair T >= %s (delta %s)" % (mp.nstr(T3, 6), mp.nstr(d3, 4), mp.nstr(T1, 5), mp.nstr(d1, 4)))
need(abs(T3 - 18534) < 1 and abs(d3 - mp.mpf('1.06e-7')) < mp.mpf('1e-9'), "triple row")
need(abs(T1 - mp.mpf('0.2253')) < mp.mpf('1e-4') and abs(d1 - mp.mpf('0.0703')) < mp.mpf('1e-4'), "pair row")
print("RESULT:", "all as stated" if ok else "FAILED")
sys.exit(0 if ok else 1)
