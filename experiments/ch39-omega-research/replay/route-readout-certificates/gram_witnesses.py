from collections import defaultdict
from itertools import combinations, product
from functools import cache
from flint import fmpq, fmpq_mat as Mat


def mul(a, b):
    w, x, y, z = a
    t, i, j, k = b
    return (
        w * t - x * i - y * j - z * k,
        w * i + x * t + y * k - z * j,
        w * j - x * k + y * t + z * i,
        w * k + x * j - y * i + z * t,
    )


def conj(q):
    return (q[0], -q[1], -q[2], -q[3])


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


@cache
def next_edges(x):
    rotors = [(1,) + q for q in product((1, -1), repeat=3)]
    out = {}
    for l, r in product(rotors, repeat=2):
        t = mul(mul(l, x), conj(r))
        assert all(v % 4 == 0 for v in t)
        y = tuple(v // 4 for v in t)
        if dot(x, y) == 24:
            h = mul(conj(y), x)
            out[y] = (36 + h[0], *h[1:])
    return out


groups = defaultdict(lambda: defaultdict(list))


def visit(w, h, n):
    if n > 2:
        return
    if len(w) == 7:
        groups[w[1], w[5], w[6], h][n].append(w)
        return
    for y, t in next_edges(w[-1]).items():
        if y not in w and tuple(-v for v in y) not in w:
            visit(w + (y,), mul(t, h), n + int(len(w) > 1 and dot(w[-2], y) == 16))


visit(((-2, 4, 4, 0),), (1, 0, 0, 0), 0)
pairs = [(a, b) for g in groups.values() for a in g[1] for b in g[2]]
assert len(pairs) == 152


@cache
def coeff(x, y):
    axes = ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))

    def rot(q):
        return [mul(mul(q, s), conj(q))[1:] for s in axes]

    X, Y = rot(x), rot(y)
    return [dot(X[k], Y[k]) for k in range(3)] + [
        dot(X[i], Y[j]) + dot(X[j], Y[i]) for i, j in combinations(range(3), 2)
    ]


def psd(v):
    a, b, c, d, e, f = v
    return (
        min(
            a,
            b,
            c,
            a * b - d * d,
            a * c - e * e,
            b * c - f * f,
            a * b * c + 2 * d * e * f - a * f * f - b * e * e - c * d * d,
        )
        >= 0
    )


def cov(v):
    x, y, z = v
    return [fmpq(t, dot(v, v)) for t in (x * x, y * y, z * z, x * y, x * z, y * z)]


I = [fmpq(1, 3)] * 3 + [0] * 3
seeds = [I + I] + [
    cov(u) + cov(v)
    for u, v in [
        ((-1, 3, -2), (3, 2, 3)),
        ((-2, -3, -2), (0, -1, 2)),
        ((1, 1, 1), (-1, -2, -2)),
    ]
]


def collision(ticks):
    skipped_free = False
    for a, b in pairs:
        A = Mat(
            [
                coeff(a[i], a[j]) + [-x for x in coeff(b[i], b[j])] + [0]
                for i, j in combinations(ticks, 2)
            ]
            + [[1, 1, 1, 0, 0, 0] + [0] * 6 + [1], [0] * 6 + [1, 1, 1, 0, 0, 0, 1]]
        )
        E, r = A.rref()
        if all(E[r - 1, k] == 0 for k in range(12)):
            continue
        H = Mat([[E[i, j] for j in range(12)] for i in range(r)])
        d = Mat([[E[i, 12]] for i in range(r)])
        if r == 12:
            probes = [d]
        else:
            T = H.transpose() * (H * H.transpose()).inv()
            probes = []
            for seed in seeds:
                z = Mat([[i] for i in seed])
                probes.append(z + T * (d - H * z))
        for v in probes:
            x = list(v)
            if psd(x[:6]) and psd(x[6:]):
                assert all(n == 0 for n in A * Mat([[u] for u in x] + [[-1]]))
                return a, b, tuple(map(str, x))
        # For a universal separation we require full rank in every consistent system.
        if r < 12:
            skipped_free = True
    assert not skipped_free, (
        "a free system would need a separate infeasibility certificate"
    )
    return False


if __name__ == "__main__":
    import json

    for ticks in combinations(range(7), 4):
        witness = collision(ticks)
        assert witness
        a, b, covariance = witness
        print(
            json.dumps(
                {
                    "ticks": ticks,
                    "one_turn_path": a,
                    "two_turn_path": b,
                    "covariance_one": covariance[:6],
                    "covariance_two": covariance[6:],
                }
            )
        )
    success = [
        "".join(map(str, t)) for t in combinations(range(7), 5) if collision(t) is False
    ]
    print("separating five-tick schedules", success)
    assert len(success) == 13
