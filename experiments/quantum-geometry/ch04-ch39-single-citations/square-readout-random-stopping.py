"""Finite checks for square-readout-random-stopping.md. Standard library only, exact arithmetic."""

from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import gcd, prod

checks = 0
PRIME = 1000003


def check(name, condition):
    global checks
    if not condition:
        raise SystemExit(f"FAIL {name}")
    checks += 1
    print(f"ok   {name}")


def sign(p):
    return (-1) ** sum(p[i] > p[j] for i, j in combinations(range(len(p)), 2))


def det(m):
    return sum(sign(p) * prod(m[i][p[i]] for i in range(len(m))) for p in permutations(range(len(m))))


def antisymmetric_probability(r):
    """<Omega| R x ... x R |Omega> for the normalized antisymmetric vector Omega."""
    d = len(r)
    perms = list(permutations(range(d)))
    return sum(sign(p) * sign(q) * prod(r[p[i]][q[i]] for i in range(d))
               for p in perms for q in perms) / F(len(perms))


SAMPLES = {
    2: [[[F(2, 3), F(1, 5)], [F(1, 5), F(1, 3)]], [[F(1, 2), F(0)], [F(0), F(1, 2)]],
        [[F(9, 10), F(3, 10)], [F(3, 10), F(1, 10)]]],
    3: [[[F(1, 2), F(1, 10), F(0)], [F(1, 10), F(3, 10), F(1, 20)], [F(0), F(1, 20), F(1, 5)]]],
}


def probability_checks():
    for d, matrices in SAMPLES.items():
        for k, r in enumerate(matrices, 1):
            check(f"d={d}, sample {k}: antisymmetric projector has probability det R = {det(r)}",
                  antisymmetric_probability(r) == det(r))


def bound_checks():
    """delta^(d+3)/2 <= f <= delta/2, tested as delta^2 <= |R^-1 u|^-2 <= 1 for diagonal R."""
    spectra = [(F(1, 3), F(2, 3)), (F(1, 100), F(99, 100)), (F(1, 6), F(1, 3), F(1, 2)),
               (F(1, 8),) * 8, tuple(F(i, 36) for i in range(1, 9))]
    for s in spectra:
        delta = prod(s)
        ok = True
        for w in product((0, 1, 5), repeat=min(len(s), 5)):
            w = w + (1,) * (len(s) - len(w))  # weights proportional to the squares of u_i
            if sum(w):
                square = sum(F(a, sum(w)) / l ** 2 for a, l in zip(w, s))
                ok = ok and 1 <= square <= 1 / delta ** 2
        check(f"d={len(s)}: 1 <= |R^-1 u| <= 1/det R on a grid of directions, det R = {delta}", ok)


def sphere_moment(a, b):
    """d=8, A = diag(a x4, b x4). Integral of t (a t + b (1-t))^-5 against the law of
    t = u_1^2+...+u_4^2, which has density 6 t (1-t). Exact through w = a t + b (1-t)."""
    if a == b:
        return F(1, 2) / a ** 5
    # t = (w-b)/(a-b), 1-t = (a-w)/(a-b), dt = dw/(a-b)
    poly = [F(1)]
    for factor in ([-b, 1], [-b, 1], [a, -1]):
        new = [F(0)] * (len(poly) + 1)
        for i, x in enumerate(poly):
            for j, y in enumerate(factor):
                new[i + j] += x * y
        poly = new
    total = sum(c * (F(a) ** (i - 4) - F(b) ** (i - 4)) / (i - 4) for i, c in enumerate(poly))
    return 6 * total / F(a - b) ** 4


def gaussian_checks():
    for a, b in ((F(1), F(1)), (F(1), F(2)), (F(3), F(1, 2)), (F(7, 3), F(5))):
        # trace of the first block of A^-1 / (8 sqrt(det A)); sqrt(det A) = a^2 b^2
        check(f"d=8, A=diag({a} x4, {b} x4): formula (2), both blocks",
              sphere_moment(a, b) == 4 / a / (8 * a ** 2 * b ** 2)
              and sphere_moment(b, a) == 4 / b / (8 * a ** 2 * b ** 2))
    for l in (F(1, 8), F(1, 5), F(1, 20)):
        m = F(1, 4) - l  # R = diag(l x4, m x4) has trace 1
        delta = l ** 4 * m ** 4
        a, b = 1 / l ** 2, 1 / m ** 2
        success = delta / 2 * (sphere_moment(a, b) + sphere_moment(b, a))
        check(f"d=8, R=diag({l} x4, {m} x4): success probability det(R)^2 tr(R^2)/16 = {success}",
              success == delta ** 2 * (4 * l ** 2 + 4 * m ** 2) / 16)


class Span:
    """Row space over the prime field, kept in echelon form."""

    def __init__(self):
        self.rows = {}

    def reduce(self, v):
        v = [x % PRIME for x in v]
        for c in range(len(v)):
            if v[c] and c in self.rows:
                f = v[c]
                v = [(x - f * y) % PRIME for x, y in zip(v, self.rows[c])]
        return v

    def add(self, v):
        v = self.reduce(v)
        c = next((i for i, x in enumerate(v) if x), None)
        if c is not None:
            inverse = pow(v[c], -1, PRIME)
            self.rows[c] = [x * inverse % PRIME for x in v]


def tensor(vectors):
    out = [1]
    for v in vectors:
        out = [x * y for x in out for y in v]
    return out


def hyperplanes(d):
    """Pairs (integer normal, basis of the hyperplane), one for each listed direction."""
    found = []
    limit = 3 if d == 2 else 1
    for nu in product(range(-limit, limit + 1), repeat=d):
        first = next((x for x in nu if x), 0)
        if first <= 0 or gcd(*nu) != 1:
            continue
        p = nu.index(first)
        basis = []
        for i in range(d):
            if i != p:
                v = [0] * d
                v[i], v[p] = first, -nu[i]
                basis.append(v)
        found.append((nu, basis))
    return found


def singular_input_checks():
    """Property (4) gives linear equations on the d^(n+1) entries of K. They must imply K = 0 on S^n."""
    for d, largest in ((2, 5), (3, 4)):
        planes = hyperplanes(d)
        unit = [[int(i == j) for j in range(d)] for i in range(d)]
        for n in range(1, largest + 1):
            span = Span()
            size = d ** (n + 1)
            for nu, basis in planes:
                for slot in range(n):
                    choices = [unit if i == slot else basis for i in range(n)]
                    for vectors in product(*choices):
                        if len(span.rows) < size:
                            span.add(tensor([nu] + list(vectors)))
            implied = all(
                not any(span.reduce(tensor([e] + list(vectors))))
                for nu, basis in planes for vectors in product(basis, repeat=n) for e in unit)
            free = size - len(span.rows)
            check(f"d={d}, n={n}, {len(planes)} hyperplanes: K vanishes on S^n, solution space has dimension {free}",
                  implied and (free > 0) == (n > d))


if __name__ == "__main__":
    probability_checks()
    bound_checks()
    gaussian_checks()
    singular_input_checks()
    print(f"PASS {checks} checks")
