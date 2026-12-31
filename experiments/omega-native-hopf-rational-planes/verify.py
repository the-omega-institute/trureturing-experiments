"""Exact finite controls for the rational-plane note; no downloaded fixtures.

Use python3 -I -B verify.py PINNED_DIRECTORY. Universal quantifiers are proved
in README.md; this script checks its listed finite controls and source replay.
"""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path
import sys


HASHES = {
    "fixed-height.py": "c18cb092141136b45116de096f41331302b20a3e220e49381b2e1398f1297cd5",
    "verify_joint_match.py": "989dfdcbd7411d0b632044ceab2f1772696c1c06f9f8fbbd668ff7f39c9a5a1a",
    "hopf24-masks.json": "9d1cdc22706a8705cc0a26e39dbd2f5fc47e9a16462e407b22e3b5268c6ae0c2",
    "stationary-cap41-native.py": "e3f810b14612eeb84230829b1c68556088527193056ecb90bb387b559722d74c",
}
SIGNS = tuple(product((1, -1), repeat=3))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def cross(x, y):
    return (x[1] * y[2] - x[2] * y[1],
            x[2] * y[0] - x[0] * y[2],
            x[0] * y[1] - x[1] * y[0])


def outer(x):
    return tuple(x[i] * x[j] for i in range(3) for j in range(3))


def projection(m):
    n = dot(m, m)
    return tuple(Q(int(i == j)) - Q(m[i] * m[j], n)
                 for i in range(3) for j in range(3))


def projective(x):
    return tuple(-v for v in x) if next(v for v in x if v) < 0 else x


def contacts(m, counts):
    """Formula (3), checking radical identities before discarding irrationals."""
    n = dot(m, m)
    answer = set()
    for sigma in SIGNS:
        h = dot(sigma, m)
        a = tuple(Q(s) - Q(h * v, n) for s, v in zip(sigma, m))
        aa = dot(a, a)
        d = 2 * n - h * h
        if aa == 0:
            assert cross(m, sigma) == (0, 0, 0) and d < 0
            counts["parallel"] += 1
            continue
        if d < 0:
            assert aa < 1
            counts["empty-sign"] += 1
            continue
        p = tuple(-v / aa for v in a)
        q = tuple(Q(v, n) / aa for v in cross(m, sigma))
        assert aa >= 1 and any(q)
        assert dot(m, p) == dot(m, q) == 0
        assert dot(sigma, p) == -1 and dot(sigma, q) == 0
        assert dot(p, p) + d * dot(q, q) == 1 and dot(p, q) == 0
        root = isqrt(d)
        if root * root != d:
            counts["irrational-sign"] += 1
            continue
        counts["tangent" if d == 0 else "rational-secant"] += 1
        points = {tuple(x + s * root * y for x, y in zip(p, q)) for s in (-1, 1)}
        assert len(points) == (1 if d == 0 else 2)
        for w in points:
            assert dot(w, w) == 1 and dot(w, m) == 0 and dot(w, sigma) == -1
            answer.add(w)
    assert all(tuple(-v for v in w) in answer for w in answer)
    return answer


def solve_independent(columns, target):
    """Unique solution of an overdetermined rational system, or None."""
    k = len(columns)
    rows = [[*(Q(c[j]) for c in columns), Q(target[j])] for j in range(len(target))]
    pivot = 0
    for col in range(k):
        found = next((j for j in range(pivot, len(rows)) if rows[j][col]), None)
        if found is None:
            return None
        rows[pivot], rows[found] = rows[found], rows[pivot]
        scale = rows[pivot][col]
        rows[pivot] = [v / scale for v in rows[pivot]]
        for j in range(len(rows)):
            if j != pivot:
                scale = rows[j][col]
                rows[j] = [a - scale * b for a, b in zip(rows[j], rows[pivot])]
        pivot += 1
    if any(not any(row[:k]) and row[k] for row in rows):
        return None
    return tuple(rows[j][k] for j in range(k))


def isotropic(m, points):
    moments = sorted({outer(w) for w in points})
    target = (Q(1), *(v / 2 for v in projection(m)))
    for k in range(1, min(3, len(moments)) + 1):
        for chosen in combinations(moments, k):
            weights = solve_independent([(Q(1), *v) for v in chosen], target)
            if weights is not None and all(v >= 0 for v in weights):
                assert sum(weights) == 1
                assert all(sum(w * v[j] for w, v in zip(weights, chosen)) == target[j + 1]
                           for j in range(9))
                return chosen, weights
    return None


def finite_contacts():
    normals = [m for m in product(range(-3, 4), repeat=3)
               if any(m) and next(v for v in m if v) > 0 and gcd(*m) == 1]
    normals.append((1, 3, 4))
    counts = Counter()
    all_points = {}
    feasible = 0
    for m in normals:
        points = contacts(m, counts)
        all_points[m] = points
        feasible += isotropic(m, points) is not None
    assert not all_points[(1, 1, 1)]
    assert isotropic((0, 0, 1), all_points[(0, 0, 1)]) is not None
    assert counts["tangent"] and counts["parallel"]
    m = (1, 3, 4)
    v, w = (Q(2, 3), Q(-2, 3), Q(1, 3)), (Q(6, 7), Q(2, 7), Q(-3, 7))
    assert {projective(x) for x in all_points[m]} == {v, w}
    assert len(all_points[m]) == 4 and isotropic(m, all_points[m]) is None
    r = dot(v, w)
    assert r == Q(5, 21)
    half_pi = tuple(x / 2 for x in projection(m))
    f = tuple((a + b) / 2 - c for a, b, c in zip(outer(v), outer(w), half_pi))
    assert dot(f, f) == r * r / 2 == Q(25, 882)
    for x in (v, w):
        assert dot(f, tuple(a - b for a, b in zip(outer(x), half_pi))) == r * r / 2
    # e=(m cross v)/sqrt(26); a,b=(v +/- e)/sqrt(2).
    e_num = cross(m, v)
    assert dot(e_num, e_num) == 26 and dot(e_num, v) == dot(e_num, m) == 0
    assert dot(v, v)**2 / 2 == Q(1, 2)  # both squared projections
    print(f"Contacts: {len(normals)} primitive normals; {8 * len(normals)} sign cases; "
          f"{feasible} feasible moment hulls; categories {dict(sorted(counts.items()))}.")
    print("(1,3,4): four rational contacts, infeasible isotropy, kappa=5/42, "
          "mean-matched whole-plane gap=5/21; selected pair exact.")
    return all_points


@dataclass(frozen=True)
class Quad:
    """a+b*sqrt(5), with exact ordered-field comparisons via sign()."""
    a: Q = Q(0)
    b: Q = Q(0)

    def __add__(self, other):
        other = quad(other)
        return Quad(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Quad(-self.a, -self.b)

    def __sub__(self, other):
        return self + -quad(other)

    def __rsub__(self, other):
        return quad(other) + -self

    def __mul__(self, other):
        other = quad(other)
        return Quad(self.a * other.a + 5 * self.b * other.b,
                    self.a * other.b + self.b * other.a)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = quad(other)
        denominator = other.a * other.a - 5 * other.b * other.b
        assert denominator
        return self * Quad(other.a / denominator, -other.b / denominator)

    def sign(self):
        if self.b == 0:
            return (self.a > 0) - (self.a < 0)
        if self.a == 0 or (self.a > 0) == (self.b > 0):
            return 1 if self.b > 0 else -1
        difference = self.a * self.a - 5 * self.b * self.b
        assert difference  # sqrt(5) is irrational
        return (1 if self.a > 0 else -1) * (1 if difference > 0 else -1)


def quad(x):
    return x if isinstance(x, Quad) else Quad(Q(x))


def launch_direction(native, sigma, a, b):
    z = (a, *(b * s for s in sigma))
    bar = native["conjugate"](z)
    w0 = (0, -sigma[0], 0, 0)
    numerator = native["multiply"](native["multiply"](bar, w0), z)
    n = a * a + 3 * b * b
    assert numerator[0] == 0
    return tuple(Q(x, n) for x in numerator[1:])


def chart_controls(native):
    sigma = (1, -1, -1)
    # m=(1,1,1) gives -A^2+5B^2=0. t*=sqrt(5)/5 is irrational.
    t = Quad(Q(0), Q(1, 5))
    assert 5 * t * t == Quad(Q(1))
    low, high = Q(4, 9), Q(17, 38)
    assert 5 * low * low < 1 < 5 * high * high
    assert high.numerator * low.denominator - low.numerator * high.denominator == 1
    lam = (t - low) / (high - low)
    assert lam.sign() > 0 and (1 - lam).sign() > 0
    assert (1 - lam) * low + lam * high == t
    ideal = ((t * t - 1) / (1 + 3 * t * t),
             2 * t * (t - 1) / (1 + 3 * t * t),
             2 * t * (t + 1) / (1 + 3 * t * t))
    assert sum(ideal, Quad()) == Quad() and dot(ideal, ideal) == Quad(Q(1))
    endpoints = [launch_direction(native, sigma, q, p) for p, q in ((4, 9), (17, 38))]
    moments = [outer(x) for x in endpoints]
    mixed = tuple((1 - lam) * a + lam * b for a, b in zip(*moments))
    error = tuple(a - b for a, b in zip(mixed, outer(ideal)))
    variance = (t - low) * (high - t)
    # A stronger Frobenius control on this instance implies the claimed op bound.
    assert variance.sign() > 0
    assert (36 * variance * 36 * variance - dot(error, error)).sign() >= 0
    normal_excess = sum(mixed, Quad()) / 3
    assert normal_excess.sign() > 0
    assert (12 * variance - normal_excess).sign() >= 0
    for a, b, expected in ((3, -1, (Q(-2, 3), Q(2, 3), Q(-1, 3))),
                           (5, 1, (Q(-6, 7), Q(-2, 7), Q(3, 7)))):
        direction = launch_direction(native, sigma, a, b)
        assert direction == expected and dot((1, 3, 4), direction) == 0
        # -A^2+2AB+15B^2=(-A+5B)(A+3B).
        assert -a * a + 2 * a * b + 15 * b * b == 0
    print("Charts: rational roots -1/3,1/5 for (1,3,4); "
          "5t^2-1 irreducible for (1,1,1); bracket 4/9 < sqrt(5)/5 < 17/38; "
          "exact barycentric cancellation and second-order bounds passed.")


def adjacent_controls(native, all_points):
    multiply, apply = native["multiply"], native["apply"]
    conjugate = native["conjugate"]
    vectors = [v for v in product((-1, 0, 1), repeat=4) if any(v)]
    counts = Counter()
    normals = ((1, 3, 4), (1, 1, 1), (1, 1, 0))
    for index, (alpha, sigma) in enumerate(product(SIGNS, repeat=2), 1):
        left = (Q(1, 2), *(Q(s, 2) for s in alpha))
        right = (Q(1, 2), *(Q(s, 2) for s in sigma))
        matrix = native["LETTERS"][index]
        assert all((2 * x).denominator == 1 for row in matrix for x in row)
        for v in vectors:
            gv = multiply(multiply(left, v), conjugate(right))
            assert gv == apply(matrix, v)
            r = dot(v, v)
            relative_num = multiply(conjugate(v), gv)
            assert all((2 * x).denominator == 1 for x in relative_num)
            c, *z = (x / r for x in relative_num)
            assert c == dot(v, gv) / r
            assert dot(sigma, z) == c - 1 and c * c + dot(z, z) == 1
            if c < 0:
                counts["nonshortest"] += 1
            elif c > 0:
                counts["positive-scalar"] += 1
                assert c >= Q(1, 2 * r)
            else:
                counts["half-turn"] += 1
                for m in normals:
                    numerator = 2 * r * dot(m, z)
                    assert numerator.denominator == 1
                    if numerator:
                        assert dot(m, z)**2 / dot(m, m) >= Q(1, 4 * dot(m, m) * r * r)
                    else:
                        assert tuple(z) in all_points[m]
    assert counts["half-turn"] and counts["positive-scalar"]
    print(f"Adjacent integrality: 64 factor pairs x {len(vectors)} integer sources "
          f"= {64 * len(vectors)} independent quaternion/matrix checks; {dict(counts)}.")


def pinned_replay(directory):
    for name, expected in HASHES.items():
        assert sha256((directory / name).read_bytes()).hexdigest() == expected, name
    print("Authenticated all four predecessor SHA-256 hashes.")
    helper = run_path(str(directory / "fixed-height.py"))
    sys.argv = [str(directory / "verify_joint_match.py"), str(directory / "stationary-cap41-native.py")]
    earlier = run_path(sys.argv[0])
    native, words = earlier["K"], earlier["words"]
    # Reuse the exact quaternion primitive; the helper supplies conjugation.
    native["conjugate"] = helper["conjugate"]
    assert len(words) == 23 and sum(map(len, words)) == 710
    assert all(2 <= len(word) <= 41 for word in words)
    assert min(w.lo for w in earlier["weights"]) > 0
    assert Q(6, 5) * earlier["mass"] < Q(9, 10)
    matrix, inverse = earlier["matrix"], earlier["inverse"]
    original = [[Q(sum(bit != word[(t + s) % len(word)]
                       for t, bit in enumerate(word)), len(word)) for word in words]
                for s in range(1, 24)]
    assert all(matrix[i][j] == Q(6, 5) * original[i][j]
               for i in range(23) for j in range(23))
    for i in range(23):
        for j in range(23):
            assert sum(original[i][k] * Q(6, 5) * inverse[k][j]
                       for k in range(23)) == int(i == j)
    table, families = helper["make_table"](native, words)
    checks = 0
    launches = [(sigma, 1, 0) for sigma in families]
    launches += [((1, -1, -1), a, b) for a, b in ((3, -1), (5, 1), (9, 4), (38, 17))]
    heights = []
    for sigma, a, b in launches:
        payloads, count = helper["replay_launch"](native, table, families[sigma], sigma, a, b)
        checks += count
        n = a * a + 3 * b * b
        assert dot(payloads[0], payloads[1]) == 0
        for word in words:
            for s in range(1, 24):
                # Every sampled origin is either a match or this same orthogonal pair.
                assert all(dot(payloads[bit], payloads[word[(t + s) % len(word)]])
                           in (0, n) for t, bit in enumerate(word))
        qmax = max(row.source for cycle in families[sigma][1] for row in cycle.rows)
        heights.append(qmax * qmax * n)
    assert len(table) + 1 == 2841 and all(row.source > 0 and row.target > 0 for row in table)
    print(f"Pinned signed-target replay: 23 positive masks, period sum 710, "
          f"original mass < 9/10 on the full window; exact 6/5 matrix conversion.")
    print(f"Fixed rows: 2841 including hold; {len(launches)} launches; "
          f"{checks} addressed state-row checks; all 23 shortest lags checked; "
          f"maximum replayed full-height squared {max(heights)}.")
    return native


def main():
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit("Use python3 -I -B verify.py PINNED_DIRECTORY")
    native = pinned_replay(Path(sys.argv[1]).resolve())
    all_points = finite_contacts()
    chart_controls(native)
    adjacent_controls(native, all_points)
    print("PASS: exact finite controls; universal theorem and rates are proved in README.md.")


if __name__ == "__main__":
    main()
