"""Decide the bounded-rank rational Robin sentence T_k(g, K) of Appendix C.13.6 in integers.

Sentence for one integer n:  y = sigma(n)/(g n),  y < K,  U(y) < K,  U(U(y)) <= n,
with U(y) = (K/(K-y))^K and K a power of two.  U is increasing, so a family of integers with
sigma(n)/n <= H and n >= N satisfies the sentence as soon as the pair (H, N) does.

Arithmetic.  H is an exact fraction and N an exact integer.  K/(K-y) is scaled by 2^b and rounded
to an integer; K = 2^s is reached by s squarings, each followed by division by 2^b.  Rounding every
step up gives an upper bound of U, rounding every step down a lower bound.  A pair is accepted only
when the upper bounds prove the three inequalities, and an integer is declared a violator only
when the lower bounds refute one of them.  A node that is neither aborts the run.

Step 1 lists every violator whose exponents are non-increasing on the first primes
(compressed form).  Compression keeps the number of prime factors, does not increase n
and does not decrease sigma(n)/n, so a rank without compressed violators has no violator,
and otherwise every violator of that rank is at least the smallest compressed one.
Step 2 lists all violators of such a rank.

Run with Python, no third-party package:
    python bounded-rank-robin-certificate.py [g_num g_den K rank b]
Defaults 177 100 1024 23 64.  The run also lists every violator up to the smallest violator
above 5040, whatever its number of prime factors."""
import sys


def primes_up_to(limit):
    sieve = bytearray([1]) * (limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, int(limit**0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytearray(len(sieve[i * i :: i]))
    return [i for i in range(limit + 1) if sieve[i]]


PRIMES = primes_up_to(3_000_000)


class Decider:
    def __init__(self, g_num, g_den, big_k, bits):
        self.s = big_k.bit_length() - 1
        if big_k != 1 << self.s or self.s < 1:
            raise ValueError("K must be a power of two")
        self.g_num, self.g_den, self.k, self.b = g_num, g_den, big_k, bits
        self.kb = big_k << bits
        self.tests = 0

    @staticmethod
    def sup(p):
        """p/(p-1): strict upper bound of sigma(p^a)/p^a over all a."""
        return (p, p - 1)

    @staticmethod
    def ratio(p, a):
        """sigma(p^a)/p^a."""
        return (p ** (a + 1) - 1, p**a * (p - 1))

    def _power(self, x, limit, up):
        """x is v * 2^b rounded up (down) for some v >= 1.  Returns v^K * 2^b rounded up (down),
        or None as soon as an intermediate value exceeds limit; later values are not smaller."""
        add = (1 << self.b) - 1 if up else 0
        for _ in range(self.s):
            x = (x * x + add) >> self.b
            if x > limit:
                return None
        return x

    def _upper(self, a, d, n):
        """Upper bound of U(U(y)) * 2^b for K/(K-y) = a/d, or None when the bounds cannot prove
        U(y) < K and U(U(y)) <= n."""
        u = self._power(-(-(a << self.b) // d), self.kb - 1, True)
        if u is None:
            return None
        return self._power(-(-(self.k << (2 * self.b)) // (self.kb - u)), n << self.b, True)

    def holds(self, h, n):
        """True only when the pair (h, n) certainly satisfies the sentence."""
        self.tests += 1
        a = self.k * h[1] * self.g_num  # K - y = (a - c) / (h[1] * g_num)
        c = h[0] * self.g_den
        return c < a and self._upper(a, a - c, n) is not None

    def status(self, h, n):
        """+1: the pair certainly satisfies the sentence; -1: certainly not; 0: undecided."""
        self.tests += 1
        a = self.k * h[1] * self.g_num
        c = h[0] * self.g_den
        if c >= a:
            return -1  # y >= K
        d = a - c
        u = self._power((a << self.b) // d, self.kb - 1, False)
        if u is None:
            return -1  # U(y) >= K
        if self._power((self.k << (2 * self.b)) // (self.kb - u), n << self.b, False) is None:
            return -1  # U(U(y)) > n whenever U(y) < K
        return 1 if self._upper(a, d, n) is not None else 0

    def excess(self, h, n):
        """Upper bound of U(U(y))/n as a float, for display."""
        a = self.k * h[1] * self.g_num
        d = a - h[0] * self.g_den
        u = self._power(-(-(a << self.b) // d), self.kb - 1, True)
        if u is None:
            return float("inf")
        top = self._power(-(-(self.k << (2 * self.b)) // (self.kb - u)), n << (self.b + 8), True)
        return float("inf") if top is None else top / (n << self.b)


def times(h, r):
    return (h[0] * r[0], h[1] * r[1])


def value(factors):
    n = 1
    for p, a in factors:
        n *= p**a
    return n


def compressed_violators(dec, rank, cap=None):
    """All violators 2^a1 3^a2 ... with a1 >= a2 >= ... >= 1 and at most `rank` primes."""
    found = []
    first = PRIMES[:rank]

    def completions_hold(j, h, n, b):
        # the node has j primes; completions append t more primes with exponents <= b
        for t in range(rank - j + 1):
            if t:
                p = first[j + t - 1]
                h = times(h, dec.ratio(p, b))
                n = n * p
            if cap is not None and n > cap:
                return True
            if not dec.holds(h, n):
                return False
        return True

    def descend(exps, h, n):
        j = len(exps)
        s = dec.status(h, n)
        if s == 0:
            raise RuntimeError("undecided compressed node %r; raise b" % (exps,))
        if s == -1:
            found.append(tuple(zip(first[:j], exps)))
        if j == rank:
            return
        p = first[j]
        for b in range(1, exps[-1] + 1):
            h2 = times(h, dec.ratio(p, b))
            n2 = n * p**b
            if cap is not None and n2 > cap:
                break
            if not completions_hold(j + 1, h2, n2, b):
                descend(exps + [b], h2, n2)

    a = 1
    while True:
        # family: exponent of 2 at least a, t further primes, any admissible exponents
        h = dec.sup(2)
        n = 2**a
        tail_holds = True
        for t in range(rank):
            if t:
                h = times(h, dec.sup(first[t]))
                n = n * first[t]
            if cap is not None and n > cap:
                break
            if not dec.holds(h, n):
                tail_holds = False
                break
        if tail_holds:
            return found, a
        h1 = dec.ratio(2, a)
        if not completions_hold(1, h1, 2**a, a):
            descend([a], h1, 2**a)
        a += 1


def violators_of_rank(dec, m, floor, cap=None):
    """All violators with exactly m distinct primes, given that each of them is at least floor."""
    found = []

    def passes(h, n):
        return dec.holds(h, n) or dec.holds(h, floor)

    def descend(count, last, factors, h, n):
        if count == m:
            s = dec.status(h, n)
            if s == 0:
                raise RuntimeError("undecided integer %r; raise b" % (factors,))
            if s == -1:
                found.append(tuple(factors))
            return
        rest = m - count - 1
        qi = last + 1
        while True:
            q = PRIMES[qi]
            tail = PRIMES[qi + 1 : qi + 1 + rest]
            if len(tail) < rest:
                raise RuntimeError("prime table too short")
            h_tail = (1, 1)
            n_tail = 1
            for p in tail:
                h_tail = times(h_tail, dec.sup(p))
                n_tail *= p
            h_all = times(times(h, dec.sup(q)), h_tail)
            n_min = n * q * n_tail
            if (cap is not None and n_min > cap) or passes(h_all, n_min):
                return  # larger q only lowers h_all and raises n_min
            a = 1
            while True:
                n_a = n * q**a * n_tail
                if (cap is not None and n_a > cap) or passes(h_all, n_a):
                    break  # larger exponents only raise n_a
                h_q = times(h, dec.ratio(q, a))
                if not passes(times(h_q, h_tail), n_a):
                    descend(count + 1, qi, factors + [(q, a)], h_q, n * q**a)
                a += 1
            qi += 1

    descend(0, -1, [], (1, 1), 1)
    return found


def all_violators(dec, rank, cap=None):
    compressed, _ = compressed_violators(dec, rank, cap)
    by_rank = {}
    for f in compressed:
        by_rank.setdefault(len(f), []).append(value(f))
    out = []
    for m in sorted(by_rank):
        out += violators_of_rank(dec, m, min(by_rank[m]), cap)
    return by_rank, sorted(out, key=value)


def show(f):
    return " ".join("%d^%d" % (p, a) if a > 1 else str(p) for p, a in f)


def main(argv):
    g_num, g_den, big_k, rank, bits = (int(x) for x in (argv + ["177", "100", "1024", "23", "64"][len(argv) :])[:5])
    dec = Decider(g_num, g_den, big_k, bits)
    print("g = %d/%d, K = %d, ranks 1..%d, grid 2^-%d" % (g_num, g_den, big_k, rank, bits))

    by_rank, viol = all_violators(dec, rank)
    print("ranks with compressed violators:", {m: len(v) for m, v in sorted(by_rank.items())})
    small = [f for f in viol if value(f) <= 5040]
    large = [f for f in viol if value(f) > 5040]
    print("violators with n <= 5040: %d, largest %d" % (len(small), max(map(value, small), default=0)))
    print("violators with n > 5040: %d" % len(large))
    for f in large:
        h = (1, 1)
        for p, a in f:
            h = times(h, dec.ratio(p, a))
        n = value(f)
        print("  omega = %d  n = %d = %s  U(U(y))/n <= %.5f" % (len(f), n, show(f), dec.excess(h, n)))
    ranks_large = sorted({len(f) for f in large})
    top = (ranks_large[0] - 1) if ranks_large else rank
    print("T_k(%d/%d, %d) holds for every k <= %d" % (g_num, g_den, big_k, top))

    if large:
        n0 = value(large[0])
        m_max = 0
        prod = 1
        while prod * PRIMES[m_max] <= n0:
            prod *= PRIMES[m_max]
            m_max += 1
        _, below = all_violators(dec, m_max, cap=n0)
        mid = [value(f) for f in below if 5040 < value(f) < n0]
        print("integers below n0 = %d have at most %d distinct primes" % (n0, m_max))
        print("violators with 5040 < n < n0, any rank: %d" % len(mid))
        print("violators with n <= n0, any rank: %d (of which <= 5040: %d)" % (len(below), sum(value(f) <= 5040 for f in below)))
    print("comparisons:", dec.tests)


if __name__ == "__main__":
    main(sys.argv[1:])
