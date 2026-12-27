#!/usr/bin/env python3
"""Local sieve for leaf-zero-readings.md (Python 3 standard library, exact arithmetic).

Reads the sixty markings written by leaf-zero-readings.gp: a marking is a leaf
circle and one of its four anchors a, with the integral quartics G (class of
z^2 det(DQ)) and H (class of minus the determinant of K on the plane orthogonal
to a), and the support primes S.  A completing line orthogonal to a needs a
positive squarefree d supported on S with dG and dH squares at one parameter t.
For every candidate d the program searches P^1(Q_p) for such a t at the primes
below 97 and the support primes below 5000; then it excludes the sixteen classes
left on the last marking at 137 and 1319.  Run:
    gp -q leaf-zero-readings.gp > zero.log
    python3 leaf-zero-readings.py zero.log
"""
import ast
import sys
from math import isqrt, prod

checks = 0


def check(label, ok):
    global checks
    print(("ok   " if ok else "FAIL ") + label)
    if not ok:
        sys.exit(1)
    checks += 1


def primes_below(n):
    return [p for p in range(2, n) if all(p % q for q in range(2, isqrt(p) + 1))]


def ev(cs, x):
    """Value at x of the polynomial with descending coefficients cs."""
    r = 0
    for c in cs:
        r = r * x + c
    return r


def key(n, p):
    """(valuation, unit class) of the nonzero integer n at p: the unit class is the
    Legendre symbol for odd p and the residue mod 8 for p = 2."""
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    if p == 2:
        return e, n % 8
    return e, 1 if pow(n % p, (p - 1) // 2, p) == 1 else -1


def status(n, p, k, dc):
    """For t in a class mod p^k on which the value is n mod p^k, decide whether
    d*value is a square in Q_p (1), is not (-1), or is undetermined (0); dc is the
    class (valuation parity, unit class) of d."""
    if n % p ** k == 0:
        return 0
    e, u = key(n, p)
    if (e + dc[0]) % 2:
        return -1
    if p > 2:
        return 1 if u * dc[1] == 1 else -1
    w = (n // p ** e) * dc[1]
    m = 1 << min(3, k - e)
    if (w - 1) % m:
        return -1
    return 1 if k - e >= 3 else 0


def possible(G, H, p, dc):
    """False if no t in P^1(Q_p) makes d*G(t) and d*H(t) both squares; True if one
    is found or the search reaches its depth (a conservative answer)."""
    depth = 20 if p <= 3 else 9 if p <= 11 else 4
    for A, B, start in ((G, H, range(p)), (G[::-1], H[::-1], (0,))):   # t in Z_p, 1/t in pZ_p
        stack = [(x, 1) for x in start]
        steps = 0
        while stack:
            x, k = stack.pop()
            steps += 1
            a, b = status(ev(A, x), p, k, dc), status(ev(B, x), p, k, dc)
            if min(a, b) < 0:
                continue
            if (a == 1 and b == 1) or k >= depth or steps > 60000:
                return True
            stack.extend((x + j * p ** k, k + 1) for j in range(p))
    return False


def excluded_at(cs, d, p):
    """d*F(t) has odd valuation or a non-residue unit part for every t in P^1(Q_p):
    every nonzero value mod p is a non-residue, and at a zero mod p the derivative
    vanishes mod p while the value does not vanish mod p^2."""
    for a, ts in ((cs, range(p)), (cs[::-1], (0,))):
        der = [(len(a) - 1 - i) * c for i, c in enumerate(a[:-1])]
        for t in ts:
            v = d * ev(a, t)
            if v % p:
                if pow(v % p, (p - 1) // 2, p) == 1:
                    return False
            elif v % (p * p) == 0 or d * ev(der, t) % p:
                return False
    return True


rows = [ast.literal_eval(line) for line in open(sys.argv[1]).read().splitlines()]
end = rows.pop()
check("sixty markings from the GP part", end[0] == "end" and end[1] == 60 and len(rows) == 60)
small = primes_below(97)
left = {}
for k, G, H, S, idx in rows:
    ds = [1]
    for p in S:
        ds += [d * p for d in ds]
    if idx[0] == idx[3]:
        # the moving leaf: H is a constant multiple of z^2, so d is its squarefree class
        c = H[-1]
        d = prod(p for p in S if c % p == 0 and key(c, p)[0] % 2) if c > 0 else None
        rest = c // prod(p ** key(c, p)[0] for p in S if c % p == 0) if c > 0 else 0
        ds = [d] if c > 0 and isqrt(rest) ** 2 == rest and d in ds else []
    before = len(ds)
    for p in sorted(set(small) | {p for p in S if p < 5000}):
        if not ds:
            break
        classes = {d: (key(d, p)[0] % 2, key(d, p)[1]) for d in ds}
        yes = {c for c in set(classes.values()) if possible(G, H, p, c)}
        ds = [d for d in ds if classes[d] in yes]
    print("   marking %2d %s: %d classes, %d left" % (k, idx, before, len(ds)))
    if ds:
        left[k] = (G, H, ds, idx)
check("only marking 24 (original leaf 2, centre 4, anchor 4) keeps classes", list(left) == [24])
G, H, ds, idx = left[24]
check("sixteen classes on marking 24", len(ds) == 16)
n137 = n1319 = 0
for d in ds:
    a, b = excluded_at(G, d, 137), excluded_at(H, d, 1319)
    n137 += a
    n1319 += b
    check("d = %d excluded at 137 (dG) or 1319 (dH)" % d, a or b)
check("eight at 137 and eight at 1319", n137 == 8 and n1319 == 8)
print("PASS %d checks" % checks)
