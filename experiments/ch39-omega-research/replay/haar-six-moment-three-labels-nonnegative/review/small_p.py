"""Lemma 6 for p = 3 and 5 (not tabulated in the note): is any residue
triple independent?  Exact ranks modulo p, first label over all classes."""
from itertools import product
from tk import *
import flint


def run(p):
    sq = {x * x % p for x in range(1, p)}
    inv = {a: pow(a, -1, p) for a in range(1, p)}

    def rp(q):
        q = [t % p for t in q]
        f = inv[next(t for t in q if t)]
        return tuple(t * f % p for t in q)
    rays = {rp(q) for q in product(range(p), repeat=4)
            if any(q) and sum(t * t for t in q) % p in sq}
    cls = {}
    for q in sorted(rays):
        cls.setdefault(min(rp(qmul(q, k)) for k in K4), q)
    C = sorted(cls)
    T0 = [ev(t) for t in sorted({rayc(t) for t in T12})]
    L = {c: [ev(rp(qmul(c, conj(u)))) for u in U8] for c in C}
    H0 = [int(192 * t) for t in HAAR50]
    rk = lambda rows: flint.nmod_mat([[t % p for t in r] for r in rows], p).rank()
    base = rk(T0 + [H0])
    good = 0
    n = 0
    ok1 = [c for c in C if rk(T0 + [H0] + L[c]) == 17]
    for a in ok1:
        for b in ok1:
            if b <= a or rk(T0 + [H0] + L[a] + L[b]) != 25:
                continue
            for c in ok1:
                if c <= b:
                    continue
                for k1 in K4:
                    for k2 in K4:
                        n += 1
                        y, z = qmul(b, k1), qmul(c, k2)
                        rows = T0 + [H0] + L[a] + L[b] + L[c] + [
                            ev(rp(qmul(a, conj(y)))), ev(rp(qmul(a, conj(z)))),
                            ev(rp(qmul(y, conj(z))))]
                        good += rk(rows) == 36
    # rank of all sextic monomial vectors on all rays of F_p^4
    full = rk([ev(q) for q in sorted(rays)])
    print(f"p={p}: rays {len(rays)}, classes {len(C)}, rank of T+Haar {base} (of 9), "
          f"classes with 17 independent columns {len(ok1)}, triples tested {n}, "
          f"independent {good}; rank of all unit rays {full}")
    return good


g = [run(3), run(5)]
print("RESULT:", "as stated" if g == [0, 0] else "independent triples exist")
