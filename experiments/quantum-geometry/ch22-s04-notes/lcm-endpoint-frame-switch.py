"""Frame switches of the least-common-multiple endpoints L_q.

Run from the repository root with python-flint 0.9.0:
python3 experiments/quantum-geometry/ch22-s04-notes/lcm-endpoint-frame-switch.py

Part 1 computes J(L_q) for every prime power 11 <= q < 2^20 and checks
that each dyadic band uses at most two adjacent values, increasing in q.
Part 2 checks the analytic bound of the note for bands with s >= 8.
Part 3 checks the band 256 <= q < 512.
Part 4 encloses Q_1 at the two 85-frame cutoffs q = 78*64^84 and
113*64^84 with the explicit error terms of the note.
"""

import sys
from math import isqrt

from flint import arb, ctx

CHECKS = 0


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label)
    if not condition:
        sys.exit(1)


def primes_up_to(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, isqrt(n) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytes(len(range(p * p, n + 1, p)))
    return [p for p in range(n + 1) if sieve[p]]


def prime_powers(limit):
    out = []
    for p in primes_up_to(limit):
        z = p
        while z <= limit:
            out.append((z, p))
            z *= p
    out.sort()
    return out


def main():
    ctx.prec = 256
    c = arb.const_euler().exp()
    h = arb(64).log()

    # Part 1: walk the prime powers, keeping psi(q) = ln L_q and d_q = D(odd L_q).
    limit = 2**20 - 1
    psi = arb(0)
    d = arb(1)
    exponent = {}
    table = {}
    for z, p in prime_powers(limit):
        psi += arb(p).log()
        if p > 2:
            a = exponent.get(p, 0)
            # sigma(p^(a+1))/p^(a+1) divided by sigma(p^a)/p^a
            d *= arb(p**(a + 2) - 1) / (p * (p**(a + 1) - 1))
        exponent[p] = exponent.get(p, 0) + 1
        if z < 11:
            continue
        s = z.bit_length() - 1
        j = 0
        while True:
            qj = 63 * d / (64 * arb(2)**s * arb(64)**j * c * (h / (psi + j * h)).log1p())
            if qj <= 1:
                break
            if not qj > 1:
                raise AssertionError("unresolved Q_j")
            j += 1
        table[z] = (s, j, d, psi)
    bands = {}
    ok = True
    previous = {}
    for z in sorted(table):
        s, j, _, _ = table[z]
        bands.setdefault(s, set()).add(j)
        if s in previous and j < previous[s]:
            ok = False
        previous[s] = j
    ok = ok and all(max(v) - min(v) <= 1 for v in bands.values())
    check("prime powers 11 <= q < 2^20: J(L_q) is nondecreasing in each band and takes "
          "at most two adjacent values", ok)
    mixed = sorted(s for s, v in bands.items() if len(v) == 2)
    print("     bands with two values:", mixed)

    # Part 2: the analytic bound for s >= 8.
    ln4 = arb(4).log()
    worst = arb(0)
    for s in range(8, 20001):
        x = arb(2)**s
        up = ln4 * (2 * x + (2 * x).sqrt() * (s + 1))
        low = (x - 1) * arb(2).log() - (x + 1).log()
        count = up / x.log() + (2 * x).sqrt() * (s + 1)
        bound = (up / low) * (count / (x - 1)).exp()
        if bound > worst:
            worst = bound
    check(f"for 8 <= s <= 20000 the band bound is below 32 (largest {worst.str(4)})", worst < 32)
    big = arb(2)**20000
    up = ln4 * (2 * big + (2 * big).sqrt() * 20001)
    low = (big - 1) * arb(2).log() - (big + 1).log()
    count = up / big.log() + (2 * big).sqrt() * 20001
    check("at s = 20000: psi ratio bound < 4.0001 and prime-power sum < 0.001",
          up / low < arb("4.0001") and count / (big - 1) < arb("0.001"))

    # Part 3: the band 256 <= q < 512.
    band = [z for z in table if table[z][0] == 8]
    zeros = [z for z in band if table[z][1] == 0]
    ones = [z for z in band if table[z][1] == 1]
    check("band 256..511: J = 0 up to 361, J = 1 from 367 on", max(zeros) == 361 and min(ones) == 367
          and all(z < 367 for z in zeros) and all(z >= 367 for z in ones))

    def q0(z):
        s, _, dz, pz = table[z]
        return 63 * dz / (64 * arb(2)**s * c * (h / pz).log1p())

    check("0.9850 < Q_0(361) < 0.9851", q0(361) > arb("0.9850") and q0(361) < arb("0.9851"))
    check("1.0037 < Q_0(367) < 1.0038", q0(367) > arb("1.0037") and q0(367) < arb("1.0038"))
    check("q = 512 starts a new band with J = 0, and 0.7403 < Q_0(512) < 0.7404",
          table[512][1] == 0 and q0(512) > arb("0.7403") and q0(512) < arb("0.7404"))

    # Part 4: the 85-frame cutoffs, using the explicit RH error terms of the note.
    pi = arb.pi()
    results = {}
    for name, lead in (("q-", 78), ("q+", 113)):
        ln_q = arb(lead).log() + 504 * arb(2).log()
        s = 510
        sqrt_q = (ln_q / 2).exp()
        q = ln_q.exp()
        e_psi = ln_q**2 / (8 * pi * sqrt_q)
        e_mertens = (3 * ln_q + 6) / (8 * pi * sqrt_q) + 4 / sqrt_q
        psi_ball = q * (1 + arb(0, 1) * e_psi)
        eta = arb(0, 1) * e_mertens
        p_ball = 1 - arb(0, 1) * 3 / sqrt_q / 2 - 3 / sqrt_q / 2  # in [1 - 3/sqrt(q), 1]

        def qj(j):
            return 63 * ln_q * eta.exp() * p_ball / (
                128 * arb(2)**s * arb(64)**j * (h / (psi_ball + j * h)).log1p())

        results[name] = (qj(0), qj(1), qj(2))
        check(f"{name}: 2^510 <= q < 2^511", ln_q > 510 * arb(2).log() and ln_q < 511 * arb(2).log())
    a0, a1, a2 = results["q-"]
    b0, b1, b2 = results["q+"]
    check("Q_1(q-) in (0.79712, 0.79713)", a1 > arb("0.79712") and a1 < arb("0.79713"))
    check("Q_1(q+) in (1.15602, 1.15603)", b1 > arb("1.15602") and b1 < arb("1.15603"))
    check("Q_0 > 1 at both cutoffs and Q_2(q+) < 1, so J(L_q-) = 1 and J(L_q+) = 2",
          a0 > 1 and b0 > 1 and b2 < 1)
    print(f"     Q_0, Q_1, Q_2 at q-: {a0.str(8)}, {a1.str(10)}, {a2.str(6)}")
    print(f"     Q_0, Q_1, Q_2 at q+: {b0.str(8)}, {b1.str(10)}, {b2.str(6)}")

    # J of the addresses themselves: 78*64^84 = 39*2^505, 113*64^84 = 113*2^504.
    ok = True
    for odd, v2 in ((39, 505), (113, 504)):
        ln_q = arb(odd).log() + v2 * arb(2).log()
        dodd = arb(56) / 39 if odd == 39 else arb(114) / 113
        q_ratio = 63 * dodd / (64 * arb(2)**v2 * c * (h / ln_q).log1p())
        ok = ok and q_ratio < 1
    check("J(q-) = J(q+) = 0: the addresses' own rays rise from the first step", ok)
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
