"""用整数和 Fraction 复算五步四环面的最小迹、轨道和超荷矩阵。"""

from fractions import Fraction as F
from itertools import permutations, product
from math import gcd, isqrt
import json


I = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
G = tuple(tuple(F(entry) - F(1, 5) for entry in row) for row in I)
STEPS = (*I, (-1, -1, -1, -1))
U = ((0, 1, 0, 0), (-1, 0, 0, 0), (0, 0, 0, 0), (0, 0, 0, 0))
SHORT = tuple(zip(*I[2:]))
LONG = tuple(zip((1, -1, 0, 0), (3, 0, 1, 1)))
SHORT_PROJECTION_COORDS = ((F(-1, 3), F(-1, 3), 1, 0),
                           (F(-1, 3), F(-1, 3), 0, 1))


def multiply(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, column))
                       for column in zip(*b)) for row in a)


def scale(k, a):
    return tuple(tuple(k * entry for entry in row) for row in a)


def transpose(a):
    return tuple(zip(*a))


def sign_normalized(v):
    return next(entry for entry in v if entry) > 0


def det2(a):
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def integral(a):
    assert all(F(entry).denominator == 1 for row in a for entry in row)
    return tuple(tuple(int(entry) for entry in row) for row in a)


def rank_one(v):
    gv = multiply(G, tuple((entry,) for entry in v))
    five_gv = tuple(row[0] for row in integral(scale(5, gv)))
    divisor = gcd(*five_gv)
    dual = tuple(entry // divisor for entry in five_gv)
    return divisor, tuple(tuple(a * b for b in dual) for a in v)


def short_candidates(limit):
    candidates = {}
    # Q >= 3(a²+b²), g <= 5, m >= 1, so this box includes every candidate.
    radius = isqrt(5 * limit // 3)
    for a, b in product(range(-radius, radius + 1), repeat=2):
        if gcd(a, b) != 1 or not sign_normalized((a, b)):
            continue
        g, operator = rank_one((0, 0, a, b))
        q = 4 * a * a - 2 * a * b + 4 * b * b
        assert g == gcd(5, a + b) and trace(operator) == F(q, g)
        assert 2 * q == 3 * (a + b)**2 + 5 * (a - b)**2
        for multiple in range(1, limit // trace(operator) + 1):
            candidates[scale(multiple, operator)] = 1

    # G symmetry gives s-p=4t for t=q-r. The discriminant is 15t²+h²,
    # where h=q+r. Positive determinant and trace k bound both integers.
    for k in range(1, limit + 1):
        for t, h in product(range(-k, k + 1), repeat=2):
            if (h - t) % 2 or k % 2 or 15 * t*t + h*h >= k*k:
                continue
            p, s = k // 2 - 2*t, k // 2 + 2*t
            q, r = (h + t) // 2, (h - t) // 2
            if (p + q) % 3 or (r + s) % 3:
                continue
            restricted = ((p, q), (r, s))
            determinant = det2(restricted)
            assert 0 < determinant <= F(k*k, 4) and determinant % 3 == 0
            operator = multiply(SHORT, multiply(restricted, SHORT_PROJECTION_COORDS))
            candidates[integral(operator)] = 2

    for operator in candidates:
        ga = multiply(G, operator)
        assert ga == transpose(ga)
        assert not any(entry for row in operator[:2] for entry in row)
    return candidates


def long_minima():
    operators = set()
    # Trace <= 2 implies (2a+3b)^2+3b^2 <= 4 for the primitive long vector.
    for b in range(-1, 2):
        for term in range(-2, 3):
            if (term - 3*b) % 2 or term*term + 3*b*b != 4:
                continue
            a = (term - 3*b) // 2
            v = (a + 3*b, -a, b, b)
            g, operator = rank_one(v)
            assert gcd(a, b) == 1 and g == 5 and trace(operator) == 2
            assert multiply(operator, SHORT) == ((0, 0),) * 4
            operators.add(operator)
    assert len(operators) == 3
    return sorted(operators)


def tangent(order):
    return transpose(tuple(STEPS[i] for i in order[:4]))


def orbit(p, long_projection, long_operators):
    stabilizer = []
    transported = {}
    count = 0
    for order in permutations(range(5)):
        inversions = sum(a > b for i, a in enumerate(order) for b in order[i + 1:])
        if inversions % 2:
            continue
        a = tangent(order)
        ai = tangent(tuple(order.index(i) for i in range(5)))
        at = transpose(a)
        assert multiply(ai, a) == I and multiply(multiply(at, G), a) == G
        form = multiply(multiply(at, U), a)
        moved = tuple(multiply(multiply(ai, operator), a)
                      for operator in (p, long_projection))
        assert transported.setdefault(form, moved) == moved
        assert trace(moved[0]) == 2 and trace(moved[1]) == 6
        d = tuple(x - y for x, y in zip(STEPS[order.index(2)], STEPS[order.index(3)]))
        assert rank_one(d)[1] == moved[0]
        assert multiply(form, moved[0]) == scale(0, I)
        if form == U:
            stabilizer.append(order)
        count += 1
    assert (count, len(transported), len(stabilizer)) == (60, 20, 3)
    rotation = tangent((1, 4, 2, 3, 0))
    inverse = tangent((4, 0, 2, 3, 1))
    assert (1, 4, 2, 3, 0) in stabilizer and multiply(inverse, rotation) == I
    assert multiply(rotation, SHORT) == SHORT
    restricted = ((-2, -3), (1, 1))
    assert multiply(rotation, LONG) == multiply(LONG, restricted)
    assert (trace(restricted), det2(restricted)) == (-1, 1)
    assert [sum(multiply(multiply(inverse, m), rotation) == other
                for other in long_operators if other != m) for m in long_operators] == [1]*3
    return {
        "A5搬运": count, "通量背景": len(transported),
        "稳定子置换_从1起": [[i + 1 for i in order] for order in stabilizer],
        "三循环在长零平面上的矩阵": restricted,
    }


def hypercharge(short_operator):
    block = tuple(row[2:] for row in short_operator[2:])
    identity = ((1, 0), (0, 1))

    def effective(charge, sign):
        return tuple(tuple(sign * i + charge * d for i, d in zip(row_i, row_d))
                     for row_i, row_d in zip(identity, block))

    q, down = effective(1, 1), effective(2, -1)
    assert down == scale(-1, q[::-1])
    assert all(det2(effective(charge, sign)) == sign * (sign + 2 * charge) != 0
               for charge, sign in product((1, -4, 2, -3, 6, 0), (-1, 1)))

    def energy(a, b):
        return F(5, 6) * (a + b)**2 + F(1, 2) * (a - b)**2

    # At (1/10, 0) any nonzero integer shift leaves a coordinate >= 7/10
    # in absolute value. The smallest eigenvalue of the inverse Gram is 1.
    inverted = tuple(energy(*(F(row[0], 10) for row in matrix))
                     for matrix in (effective(-1, 1), effective(-2, -1)))
    assert inverted == (F(1, 75), F(2, 15)) and max(inverted) < F(49, 100)
    assert multiply(short_operator, LONG) == ((0, 0),) * 4
    return {"Q短线矩阵": q, "d^c短线矩阵": down,
            "中心反号的反例_最小归一化平方能量": list(map(str, inverted))}


def main():
    if not __debug__:
        raise RuntimeError("复算需启用 Python 断言。")
    p = rank_one((0, 0, 1, -1))[1]
    candidates = short_candidates(4)
    assert sum(trace(a) == 2 for a in candidates) == 1 and candidates[p] == 1
    assert sorted(map(trace, candidates)) == [2, 4, 4, 4, 4]
    trace_four_rank_two = next(a for a, rank in candidates.items() if rank == 2)
    assert trace_four_rank_two == ((0, 0, 0, 0), (0, 0, 0, 0),
                                   (-1, -1, 2, 1), (-1, -1, 1, 2))
    short_projection = multiply(SHORT, SHORT_PROJECTION_COORDS)
    long_projection = tuple(tuple(i - entry for i, entry in zip(irow, prow))
                            for irow, prow in zip(I, short_projection))
    three_long = integral(scale(3, long_projection))
    assert three_long == ((3, 0, 0, 0), (0, 3, 0, 0), (1, 1, 0, 0), (1, 1, 0, 0))
    for projection in (short_projection, long_projection):
        assert multiply(projection, projection) == projection
        assert multiply(G, projection) == transpose(multiply(G, projection))
        assert trace(projection) == 2
    assert multiply(short_projection, SHORT) == SHORT
    assert multiply(long_projection, LONG) == LONG
    long_operators = long_minima()
    print(json.dumps({
        "短零平面_迹至多4": [{"迹": trace(a), "秩": r, "矩阵": a}
                            for a, r in sorted(candidates.items(), key=lambda item: (trace(item[0]), item[1], item[0]))],
        "长零平面_有标记_迹2": long_operators,
        "长零平面_通量等变_最小矩阵": three_long,
        "长零平面_通量等变_最小迹": trace(three_long),
        "群作用": orbit(p, three_long, long_operators),
        "超荷": hypercharge(p),
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
