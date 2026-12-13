"""Exclude exponent -1 for mixed tribonacci edge periods. See README.md."""

from functools import lru_cache
from collections import Counter
from itertools import product

one = (1, 0, 0)
zero = (0, 0, 0)


def add(p, q):
    return tuple(a + b for a, b in zip(p, q))


def sub(p, q):
    return tuple(a - b for a, b in zip(p, q))


def mul(p, q):
    a, b, c = p
    x, y, z = q
    u = b * z + c * y
    v = c * z
    return a * x + u - v, a * y + b * x - u + 2 * v, a * z + b * y + c * x - u


def sign(p):
    """The norm has the same sign as the only real embedding."""
    a, b, c = p
    v = (c, a - c, b - c)
    w = (b - c, 2 * c - b, a - b)
    i, j, k = v
    x, y, z = w
    n = a * (j * z - k * y) - i * (b * z - c * y) + x * (b * k - c * j)
    assert n or p == zero
    return (n > 0) - (n < 0)


@lru_cache(None)
def power(n):
    if n == 0:
        return one
    if n < 0:
        return mul((1, 1, 1), power(n + 1))
    return mul((0, 1, 0), power(n - 1))


@lru_cache(16000)
def mat(v):
    """Product of run matrices with a swap. Zero denotes the limit, scaled by 2."""
    if len(v) == 1:
        length = v[0]
        if not length:
            return (1, 2, 1), zero, (2, 0, 0), zero
        return (
            tuple(sum(p) for p in zip(*(power(i) for i in range(1, length + 1)))),
            power(length),
            one,
            zero,
        )
    n = len(v) // 2
    a, b, c, d = mat(v[:n])
    e, f, g, h = mat(v[n:])
    return (
        add(mul(a, e), mul(b, g)),
        add(mul(a, f), mul(b, h)),
        add(mul(c, e), mul(d, g)),
        add(mul(c, f), mul(d, h)),
    )


def compare(v, h):
    """Sign of the Perron root minus theta**h, by the trace equation."""
    a, _, _, d = mat(v)
    target = (
        tuple(x << v.count(0) for x in power(-h))
        if 0 in v
        else add(power(-h), power(sum(v) + h))
    )
    return sign(sub(add(a, d), target))


def trace(v):
    a, b, c, d = mat(v)
    return add(a, d)


def mm(X, Y):
    a, b, c, d = X
    e, f, g, h = Y
    return (
        add(mul(a, e), mul(b, g)),
        add(mul(a, f), mul(b, h)),
        add(mul(c, e), mul(d, g)),
        add(mul(c, f), mul(d, h)),
    )


A = (one, (-1, 0, 0), zero, power(-1))
B = (power(-1), zero, (-1, 0, 0), one)


def controls():
    checked = 0
    for k in range(2, 13):
        for bits in product((0, 1), repeat=k):
            if bits[0] != 0 or bits[-1] != 1:
                continue
            v = []
            prev = None
            P = (one, zero, zero, one)
            for x in bits:
                P = mm(P, B if x else A)
                if prev != x:
                    v.append(0)
                v[-1] += 1
                prev = x
            tr = mul(add(P[0], P[3]), power(k))
            assert tr == trace(tuple(v))
            assert sign(sub(tr, add(power(-1), power(k + 1)))) == compare(tuple(v), 1)
            checked += 1
    assert checked == 2047
    print("Direct matrix comparisons", checked)


def scan(q):
    count = Counter()

    def visit(v):
        # Positive entries fix a length, -L denotes every length >= L.
        lower = compare(tuple(abs(x) for x in v), 1)
        if lower == 0:
            raise ArithmeticError(f"finite hit {v}")
        if lower > 0:
            count["above"] += 1
            return
        upper = compare(tuple(max(x, 0) for x in v), 1)
        if upper <= 0:
            assert any(x < 0 for x in v) or upper < 0
            count["below" if upper else "infinite"] += 1
            return
        j = max(x for x in v if x < 0)
        i = v.index(j)
        visit(v[:i] + (-j,) + v[i + 1 :])
        visit(v[:i] + (j - 1,) + v[i + 1 :])

    visit((-1,) * (2 * q))
    print(2 * q, "runs", count)
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    controls()
    assert compare((0, 0), 1) < 0 and compare((1,) * 12, 1) > 0
    counts = sum((scan(q) for q in range(2, 6)), Counter())
    print("Total", counts)
    assert counts == Counter(above=1600, below=1972, infinite=72)
