#!/usr/bin/env python3
"""Finite checks for the note on square values of q^L - (q-1)^L
(section 38.24 of Geometric Intuition for Quantum Computing).

N(q, L) = q^L - (q-1)^L.  The note square-differences-of-consecutive-powers.md
proves:
  Theorem 1  for q = 2^d with d >= 1, N is a square only for L <= 1 and for
             8^3 - 7^3 = 13^2;
  Theorem 2  for L = 3 the bases with a square value are q = X_k Y_{k+1}, where
             X_k + Y_k sqrt(3) = (2 + sqrt(3))^k, and 8 is the only prime power
             among them;
  Theorem 3  for L = 2 the bases are q = 2n(n+1) + 1, and for L >= 4 there is no
             square for any q >= 2 (if L is neither 6 nor divisible by 4, this
             uses a published theorem of Darmon, Merel and Poonen);
  Prop. 4    for odd L >= 3 the modulus 8 excludes every base that is not 0 or
             1 modulo 8, and for the remaining bases no fixed modulus excludes
             all L.

All arithmetic is exact integer arithmetic; there is no randomness.  The checks
cover finite ranges and support the statements there.  The theorems rest on the
proofs in the note and, where stated, on the cited theorem.

Run from the repository root:
    python3 experiments/quantum-geometry/ch38-structure-theorems/square-differences-of-consecutive-powers.py
"""
import sys
from math import gcd, isqrt, lcm

CHECKS = 0
FAILURES = 0


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label, flush=True)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected), flush=True)


def N(q, L):
    return q ** L - (q - 1) ** L


def is_square(n):
    return n >= 0 and isqrt(n) ** 2 == n


def factorization(n):
    out, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def is_prime_power(n):
    return len(factorization(n)) == 1


def is_prime(n):
    return factorization(n) == {n: 1}


def is_power_of_two(n):
    return n > 0 and n & (n - 1) == 0


def power(t, D):
    """(U, V) with (1 + w)^t = U + V w, where w^2 = -D."""
    U, V = 1, 0
    for _ in range(t):
        U, V = U - D * V, U + V
    return U, V


# Solutions (X_k, Y_k) of X^2 - 3 Y^2 = 1.
X, Y = [1], [0]
for _ in range(1000):
    X.append(2 * X[-1] + 3 * Y[-1])
    Y.append(X[-2] + 2 * Y[-1])
FAMILY = [X[k] * Y[k + 1] for k in range(1000)]


def powers_of_two_checks():
    check("example: 8^3 - 7^3 = 169 = 13^2", (N(8, 3), 13 ** 2), (169, 169))
    hits = [(d, L) for d in range(1, 81) for L in range(2, 201) if is_square(N(2 ** d, L))]
    check("Theorem 1: d <= 80 and 2 <= L <= 200, the only square is (d,L) = (3,3)", hits, [(3, 3)])
    check("Theorem 1: N(2^d,0) = 0 and N(2^d,1) = 1 for d <= 80",
          {(N(2 ** d, 0), N(2 ** d, 1)) for d in range(1, 81)}, {(0, 1)})
    hits = [(d, L) for d in range(1, 61) for L in range(1, 101)
            if is_square(N(2 ** d, L) * 2 ** (d * L))]
    check("remark: the share 1 - ((2^d-1)/2^d)^L is the square of a rational number only for L = 1 and even d"
          " (d <= 60, 1 <= L <= 100)", hits, [(d, 1) for d in range(2, 61, 2)])

    residues = {N(2 ** d, L) % 4 for d in range(1, 81) for L in range(2, 201) if L % 2 == 0 or d == 1}
    check("section 3.1: N = 3 mod 4 for even L and for d = 1 (d <= 80, 2 <= L <= 200)", residues, {3})
    check("section 3.1: the base matters for even L, since 5^2 - 4^2 = 3^2", N(5, 2), 9)

    hits = [(a, b, L) for L in (3, 5, 7, 9) for a in range(1, 400, 2) for b in range(a, 400, 2)
            if is_power_of_two(a ** L + b ** L)]
    check("section 3.2: odd a <= b < 400, L = 3, 5, 7, 9: a^L + b^L is a power of 2 only for a = b = 1",
          hits, [(1, 1, L) for L in (3, 5, 7, 9)])

    count, bad = 0, []
    for d in range(3, 10):
        D = 2 ** d - 1
        for n in range(37):
            for y in range(1, isqrt(2 ** n // D) + 1, 2):
                r = 2 ** n - D * y * y
                x = isqrt(r)
                if x * x != r:
                    continue
                for a, b in ((x, y), (-x, y), (x, -y), (-x, -y)):
                    if (a - b) % 4:
                        continue
                    count += 1
                    s, rest = divmod(n - d, d - 2)
                    U, V = power(s + 1, D) if rest == 0 and s >= 0 else (0, 0)
                    if (2 ** s * a, 2 ** s * b) not in ((U, V), (-U, -V)) or U == V == 0:
                        bad.append((d, n, a, b))
    check("Lemma 3.1: all normalized odd solutions of x^2 + (2^d-1) y^2 = 2^n with 3 <= d <= 9, n <= 36"
          " are powers of 1 + w", (count, bad), (170, []))

    bad, count = [], 0
    for D in (5, 7, 25, 31, 35, 49, 127, 511, 2047):
        V, U = 0, 1
        for t in range(1, 1001):
            U, V = U - D * V, U + V
            for k in (1, 2, 3):
                if V % D ** k == 0:
                    count += 1
                    if t % D ** k:
                        bad.append((D, t, k))
    check("Lemma 3.2: D^k | V_t implies D^k | t for nine D without prime factors 2, 3, t <= 1000, k <= 3;"
          " there are 542 such divisibilities", (count, bad), (542, []))
    check("Lemma 3.2: the prime 3 must be excluded, V_3 = 0 for D = 3", power(3, 3), (-8, 0))

    hits = [(d, k) for d in range(3, 62, 2) for k in range(1, 61)
            if 2 * k * d % (d - 2) == 0 and (2 ** d - 1) ** k <= 2 * k * d // (d - 2) + 1]
    check("section 3.3: the size condition D^k <= s + 1 leaves only d = 3, k = 1 (odd d <= 61, k <= 60)",
          hits, [(3, 1)])


def depth_three_checks():
    found = []
    for y in range(200001):
        x = isqrt(3 * y * y + 1)
        if x * x == 3 * y * y + 1:
            found.append((x, y))
    check("Lemma 4.1: the solutions of X^2 - 3Y^2 = 1 with 0 <= Y <= 200000 are the pairs (X_j,Y_j)",
          found, [(X[j], Y[j]) for j in range(20) if Y[j] <= 200000])

    Q = 2_000_000
    found = [q for q in range(1, Q + 1) if is_square(3 * q * q - 3 * q + 1)]
    check("Theorem 2 (i),(iii): the q <= 2000000 with square q^3 - (q-1)^3 are 1, 8, 105, 1456, 20273, 282360",
          found, [1, 8, 105, 1456, 20273, 282360])
    check("Theorem 2 (iii): these are the numbers X_k Y_{k+1} up to the bound",
          [q for q in FAMILY if q <= Q], found)
    check("Theorem 2: 8 is the only prime power among them", [q for q in found if is_prime_power(q)], [8])
    check("section 4: the square roots are 1, 13, 181, 2521, 35113, 489061",
          [isqrt(N(q, 3)) for q in found], [1, 13, 181, 2521, 35113, 489061])

    found = []
    for q in range(1, 30001):
        for a in range(1, isqrt(q) + 1):
            if q % a == 0:
                for b, c in {(a, q // a), (q // a, a)}:
                    if b * b + 6 * b * c - 3 * c * c == 4:
                        found.append((q, b, c))
    check("Theorem 2 (ii): factorizations q = ab with a^2 + 6ab - 3b^2 = 4 for q <= 30000",
          found, [(1, 1, 1), (8, 2, 4), (105, 7, 15), (1456, 26, 56), (20273, 97, 209)])
    found = []
    for b in range(1, 200001):
        s = isqrt(12 * b * b + 4)
        if s * s == 12 * b * b + 4 and s > 3 * b:
            found.append((s - 3 * b, b))
    check("Theorem 2 (ii): positive solutions of a^2 + 6ab - 3b^2 = 4 with b <= 200000 are (X_k, Y_{k+1})",
          found, [(X[k], Y[k + 1]) for k in range(20) if Y[k + 1] <= 200000])

    bad = []
    for k in range(400):
        a, b, q = X[k], Y[k + 1], FAMILY[k]
        good = (q - 1 == X[k + 1] * Y[k] and 2 * q - 1 == Y[2 * k + 1] and X[2 * k + 1] % 2 == 0
                and N(q, 3) == (X[2 * k + 1] // 2) ** 2 and a * a + 6 * a * b - 3 * b * b == 4
                and gcd(a, b) == 1 + k % 2)
        if not good:
            bad.append(k)
    check("section 4: q = X_k Y_{k+1}, q - 1 = X_{k+1} Y_k, 2q - 1 = Y_{2k+1}, root X_{2k+1}/2,"
          " gcd 1 or 2 for even or odd k (k < 400)", bad, [])
    # q has two distinct prime factors: a, b > 1 coprime, or both even and not both powers of 2
    bad = [k for k in range(400) if not (X[k] > 1 and Y[k + 1] > 1 and
           (k % 2 == 0 or not (is_power_of_two(X[k]) and is_power_of_two(Y[k + 1]))))]
    check("Theorem 2: for k < 400 the base X_k Y_{k+1} has at least two prime factors except for k = 0, 1",
          bad, [0, 1])


def every_base_checks():
    found = [q for q in range(1, 100001) if is_square(N(q, 2))]
    check("Theorem 3: L = 2, squares for q <= 100000 exactly at q = 2n(n+1) + 1",
          found, [2 * n * (n + 1) + 1 for n in range(224) if 2 * n * (n + 1) + 1 <= 100000])
    hits = [(q, L) for L in range(4, 41) for q in range(2, 3001) if is_square(N(q, L))]
    check("Theorem 3: no square for 2 <= q <= 3000 and 4 <= L <= 40", hits, [])
    hits = [(q, L) for L in range(41, 201) for q in range(2, 101) if is_square(N(q, L))]
    check("Theorem 3: no square for 2 <= q <= 100 and 41 <= L <= 200", hits, [])

    def cases(L):
        if L % 4 == 0:
            return "4"
        if L == 6:
            return "6"
        if L % 9 == 0 or any(p >= 5 for p in factorization(L)):
            return "cited"
        return None
    check("section 5.3: every L from 4 to 5000 is a multiple of 4, equal to 6, or divisible by 9 or a prime p >= 5",
          [L for L in range(4, 5001) if cases(L) is None], [])

    hits = [q for q in range(2, 100001) if is_square(N(q, 6))]
    check("section 5.1: no square q^6 - (q-1)^6 for 2 <= q <= 100000", hits, [])
    bad = []
    for q in range(2, 5001):
        A, B, c = q ** 3 - (q - 1) ** 3, q ** 3 + (q - 1) ** 3, q * q - q + 1
        if (A * B != N(q, 6) or gcd(A, B) != 1 or B != (2 * q - 1) * c or A != 3 * c - 2
                or gcd(2 * q - 1, c) not in (1, 3) or not (q - 1) ** 2 < c < q * q):
            bad.append(q)
    check("section 5.1: the factorization of q^6 - (q-1)^6 and the gcds used there for 2 <= q <= 5000", bad, [])
    check("section 5.1: 9t^2 - w^2 is never 2 modulo 4",
          sorted({(9 * t * t - w * w) % 4 for t in range(4) for w in range(4)}), [0, 1, 3])
    hits = [k for k in range(1, 1000) if is_square(FAMILY[k] ** 3 + (FAMILY[k] - 1) ** 3)]
    check("section 5.1: q^3 + (q-1)^3 is not a square for q = X_k Y_{k+1}, 1 <= k < 1000", hits, [])

    hits = [(a, b) for a in range(2, 2501) for b in range(1, a)
            if is_square(a * a - b * b) and is_square(a * a + b * b)]
    check("Lemma 5.1: no 1 <= Y < X <= 2500 with X^2 - Y^2 and X^2 + Y^2 both squares", hits, [])

    hits = [(n, x, y) for n in (5, 7, 9, 11) for x in range(1, 301) for y in range(-x, x + 1)
            if gcd(x, y) == 1 and y and abs(x * y) > 1 and is_square(x ** n + y ** n)]
    check("cited theorem: x^n + y^n = z^2 has no solution with coprime |y| <= x <= 300, |xy| > 1, n = 5, 7, 9, 11",
          hits, [])
    check("cited theorem: coprimality is needed, 2^5 + 2^5 = 8^2", 2 ** 5 + 2 ** 5, 8 ** 2)

    hits = [(q, L) for q in range(2, 3001) if is_prime_power(q) for L in range(3, 41) if is_square(N(q, L))]
    check("Corollary: prime power bases q <= 3000 and 3 <= L <= 40, only 8^3 - 7^3", hits, [(8, 3)])


def carmichael(M):
    out = 1
    for p, k in factorization(M).items():
        if p == 2:
            out = lcm(out, 1 if k == 1 else 2 if k == 2 else 2 ** (k - 2))
        else:
            out = lcm(out, (p - 1) * p ** (k - 1))
    return out


def modulus_checks():
    bad = [(q, L) for q in range(2, 401) for L in range(3, 60, 2)
           if N(q, L) % 8 != ((1 - q) % 8 if q % 2 == 0 else q % 8)]
    check("Proposition 4(a): for odd L >= 3, N = 1 - q mod 8 for even q and N = q mod 8 for odd q (q <= 400, L <= 59)",
          bad, [])
    check("Proposition 4(a): N is a square mod 8 exactly for q = 0, 1 mod 8 (q <= 400, odd 3 <= L <= 59)",
          {q % 8 for q in range(2, 401) for L in range(3, 60, 2) if N(q, L) % 8 in (0, 1, 4)}, {0, 1})

    count, bad = 0, []
    for M in range(1, 501):
        squares = {x * x % M for x in range(M)}
        lam, e = carmichael(M), max(factorization(M).values(), default=0)
        for q in (8, 9, 16, 17, 24, 25, 32, 33, 64, 105, 128, 1456):
            Ls = [1 + 2 * lam * j for j in range(1, 20)]
            for L in [L for L in Ls if L >= max(5, e)][:3]:
                count += 1
                if (pow(q, L, M) - pow(q - 1, L, M)) % M not in squares:
                    bad.append((q, L, M))
    check("Proposition 4(b): for all M <= 500 and twelve bases q = 0, 1 mod 8, N(q,L) is a square mod M"
          " for the first three admissible L >= 5", (count, bad), (500 * 12 * 3, []))

    parts = [(2, 9), (3, 3), (5, 2), (7, 2)] + [(p, 1) for p in (11, 13, 17, 23, 31, 73, 89, 127)]
    M = 1
    for p, k in parts:
        M *= p ** k
    L = 1 + 2 * carmichael(M)
    bad = [(q, p) for q in (8, 32, 128, 512, 2048) for p, k in parts
           if (pow(q, L, M) - pow(q - 1, L, M)) % p ** k not in {x * x % p ** k for x in range(p ** k)}]
    check("Proposition 4(b): N(q,L) is a square mod M = 2^9 3^3 5^2 7^2 11 13 17 23 31 73 89 127"
          " for one L >= 5 and q = 8, 32, 128, 512, 2048", bad, [])

    needed = {}
    for L in range(5, 402, 2):
        for p in filter(is_prime, range(3, 2000, 2)):
            r = (pow(8, L, p) - pow(7, L, p)) % p
            if r and pow(r, (p - 1) // 2, p) == p - 1:
                needed[L] = p
                break
    check("remark: for q = 8 every single odd L from 5 to 401 is excluded by a prime, the least prime is at most 59"
          " and is 59 only for L = 121", (len(needed), max(needed.values()), [L for L in needed if needed[L] == 59]),
          (199, 59, [121]))


def main():
    powers_of_two_checks()
    depth_three_checks()
    every_base_checks()
    modulus_checks()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
