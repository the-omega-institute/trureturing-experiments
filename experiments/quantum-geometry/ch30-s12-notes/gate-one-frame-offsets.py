"""Checks for gate-one-frame-offsets.md (python-flint 0.9.0). Prints PASS <n> checks.

The repeated gate 1 at depths t = 2 mod 3: parent Q_t = (64^(t+1)-1)/63,
first lowest frame J_t on the ray 64^k Q_t, and the arithmetic behind the
accumulation set [L, infinity).
"""
from fractions import Fraction
from math import gcd, lcm, log
from flint import arb, ctx, fmpz

ctx.prec = 200
checks = 0


def check(condition, message):
    global checks
    if not condition:
        raise SystemExit("FAIL: " + message)
    checks += 1


C = arb.const_euler().exp()
L64 = arb(64).log()


def factor(n):
    return [(int(p), int(e)) for p, e in fmpz(n).factor()]


def D(n):
    r = Fraction(1)
    for p, e in factor(n):
        r *= Fraction(p ** (e + 1) - 1, (p - 1) * p ** e)
    return r


def ar(fr):
    return arb(fr.numerator) / arb(fr.denominator)


# 1. 4161 = 3 19 73 divides every Q_t with t = 2 mod 3; D(4161) = 5920/4161; L = -0.05779989438...
check(4161 == 3 * 19 * 73 and (64 ** 3 - 1) // 63 == 4161, "B_1 = (64^3 - 1)/63 = 4161 = 3 19 73")
check(all(((64 ** (t + 1) - 1) // 63) % 4161 == 0 for t in range(2, 600, 3)), "4161 | Q_t for t = 2 mod 3")
check(D(4161) == Fraction(5920, 4161), "D(4161) = 5920/4161")
Lval = (arb(63) * ar(D(4161)) / (64 * C)).log() / L64
check(abs(float(Lval) + 0.05779989438) < 1e-10, "L = log_64(63 D(4161)/(64 e^gamma)) = -0.05779989438...")

# 2. J_t from the exact ray agrees with the crossing rule 64^k ln(1 + 1/(u+k)) >= w, for t = 2, 5, ..., 41.
ok_rule = ok_low = True
for t in range(2, 42, 3):
    Q = (64 ** (t + 1) - 1) // 63
    DQ = D(Q)
    vals = []
    for k in range(0, 12):
        n = 64 ** k * Q
        Dn = (2 - Fraction(1, 64 ** k)) * DQ
        vals.append(C * (arb(n).log()).log() - ar(Dn))
    J = min(range(12), key=lambda k: float(vals[k]))
    ok_rule &= all((vals[k + 1] - vals[J]) > 0 for k in range(J, 11)) and all(vals[k] > vals[J] for k in range(J))
    u = arb(Q).log() / L64
    w = arb(63) * ar(DQ) / (64 * C)
    first = next(k for k in range(12) if (arb(64) ** k) * (1 + 1 / (u + k)).log() > w)
    ok_rule &= first == J
    ok_low &= float(arb(J) - arb(t).log() / L64) > float(Lval) - 0.2
check(ok_rule, "the first lowest frame is the first k with 64^k ln(1 + 1/(u+k)) >= w (t = 2..41)")
check(ok_low, "J_t - log_64 t stays above L - 0.2 for t = 2..41")

# 3. t + 1 = 3 m l: B_m and Phi_l(64^(3m)) are coprime once l does not divide B_m,
#    and small prime factors of Phi_l(64^(3m)) are 1 mod l (l not dividing 64^(3m) - 1).
ok_gcd = ok_mod = True
small_primes = [p for p in range(3, 20000, 2) if all(p % q for q in range(3, int(p ** 0.5) + 1, 2))]
for m in (1, 2, 3):
    Bm = (64 ** (3 * m) - 1) // 63
    x = 64 ** (3 * m)
    for l in (5, 7, 11, 13, 17, 19, 23, 29, 31):
        if (x - 1) % l == 0:
            continue
        Phi = (x ** l - 1) // (x - 1)
        ok_gcd &= gcd(Bm, Phi) == 1 and Bm * Phi == (64 ** (3 * m * l) - 1) // 63
        ok_mod &= all(r % l == 1 for r in small_primes if Phi % r == 0)
check(ok_gcd, "gcd(B_m, Phi_l(64^(3m))) = 1 and Q = B_m Phi_l(64^(3m)) when l does not divide 64^(3m) - 1")
check(ok_mod, "prime factors of Phi_l(64^(3m)) below 2 10^4 are 1 mod l")

# 4. Consecutive intervals overlap: m_j = lcm(1..j) < 3^j, and ln 2 + (1 + ln(18 3^j))/j < ln 64 for j >= 2.
mj = 1
ok = True
for j in range(1, 3001):
    mj = lcm(mj, j)
    ok &= mj < 3 ** j
check(ok, "lcm(1..j) < 3^j for j <= 3000")
check(all(log(2) + (1 + log(18) + j * log(3)) / j < log(64) for j in range(2, 10 ** 5)), "ln 2 + (1 + ln(18 m_j))/j < ln 64 for 2 <= j < 10^5 (and beyond, as the left side decreases)")
B2 = (64 ** 6 - 1) // 63
check(B2 == 4161 * 5 * 13 * 37 * 109 and D(B2) / D(4161) < 64, "j = 2: B_2 = 4161 5 13 37 109 and the step is below 64")

# 5. New primes entering B_{m_j} when j = p^a satisfy r = 1 mod j (B_{m_j} factored completely for j = 2, 3, 4).
ok = True
mprev = 1
for j in range(2, 5):
    mnew = lcm(mprev, j)
    if mnew != mprev:
        Bold = (64 ** (3 * mprev) - 1) // 63
        Bnew = (64 ** (3 * mnew) - 1) // 63
        for r, e in factor(Bnew):
            if Bold % r != 0 and r != j:
                ok &= r % j == 1
    mprev = mnew
check(ok, "primes new to B_{m_j} are 1 mod j for j = 2, 3, 4")
print(f"PASS {checks} checks")
