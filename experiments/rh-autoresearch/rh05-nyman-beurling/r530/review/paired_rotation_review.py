"""Independent exact-rational checks of a complete paired Bernoulli tail bound.

Finite checks support the written argument; they do not prove the infinite
identities or instantiate original physical roots. Every computed infinite
quantity retains an explicit analytic remainder.
"""

from fractions import Fraction as Q
from math import gcd, lcm
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
checks = 0


def check(p):
    global checks
    assert p
    checks += 1


def b(t):
    r = t - t.numerator // t.denominator
    return r * r - r + Q(1, 6)


def cf(a, q):
    digits = []
    p0, p1, q0, q1 = 1, 0, 0, 1
    convergents = [(0, 1)]
    while a:
        d, q, a = q // a, a, q % a
        digits.append(d)
        p0, p1 = p1, d * p1 + p0
        q0, q1 = q1, d * q1 + q0
        convergents.append((p1, q1))
    return digits, convergents


def discrepancy(a, q, start):
    counts = [0] * q
    best = 0
    for m in range(q + 1):
        if m:
            counts[a * (start + m) % q] += 1
        before = 0
        for k in range(q + 1):
            if k:
                before += counts[k - 1]
            best = max(best, abs(q * before - m * k))
    return Q(best, q)


def f(a, q, n, theta, s):
    return (b(Q(a * n, q) + (theta + 1) * s)
            - b(Q(a * n, q) + theta * s)) / s**2


def mu(q, theta, s):
    return (b(q * (theta + 1) * s) - b(q * theta * s)) / (q * s)**2


def v(a, q, start, n, theta, s):
    return sum((f(a, q, j, theta, s) - mu(q, theta, s)
                for j in range(start + 1, start + (n - start) % q + 1)), Q(0))


def interval_sum_tail(x, delta, n, k, bits=96):
    """Fixed-point enclosure of D_n plus its entire uncomputed tail."""
    z = x + delta
    den = lcm(x.denominator, z.denominator)
    xi, zi = int(x * den), int(z * den)
    scale = 1 << bits
    lower = 0
    for j in range(n + 1, k + 1):
        rx, rz = xi * j % den, zi * j % den
        numer = 6 * (rz * rz - rx * rx - den * (rz - rx))
        lower += numer * delta.denominator * scale // (
            6 * den * den * delta.numerator * j * j)
    radius = Q(1, 4 * delta * k)
    return Q(lower, scale) - radius, Q(lower + k - n, scale) + radius


def interval_profile(q, theta, mesh=4096, terminal=16, bits=96):
    """Enclose I_q by rectangles and a primitive-controlled whole tail."""
    scale = 1 << bits
    lower = 0
    count = int((Q(terminal) - Q(1, 2)) * mesh)
    for j in range(count):
        s = Q(1, 2) + Q(j, mesh)
        value = mu(q, theta, s) / mesh
        lower += value.numerator * scale // value.denominator
    total = abs(theta + 1) + abs(theta)
    radius = (2 * total / q + Q(1, q * q)) / mesh
    center = Q(0)
    for sign, c in [(1, theta + 1), (-1, theta)]:
        if c == 0:
            center += Q(sign, 6 * q * q * terminal)
        else:
            # |B3(fract(t))/3| < 1/60 and one integration by parts.
            radius += Q(1, 30 * q**3 * terminal**2) / abs(c)
    return (Q(lower, scale) + center - radius,
            Q(lower + count, scale) + center + radius)


def main():
    discrepancy_fixtures = block_fixtures = identity_fixtures = 0
    best_improvement = Q(1)
    for q in range(1, 41):
        for a in range(q):
            if gcd(a, q) != 1:
                continue
            digits, conv = cf(a, q)
            s = sum(digits)
            if a:
                check(conv[-1] == (a, q))
            denominators = sorted(set(d for _, d in conv if d < q), reverse=True)
            for m in range(q):
                rest, block_count = m, 0
                for d in denominators:
                    amount, rest = divmod(rest, d)
                    block_count += amount
                check(rest == 0)
                check(block_count <= s)
                block_fixtures += 1
            for p, d in conv[:-1]:
                check(d * d * abs(Q(a, q) - Q(p, d)) <= 1)
            for start in sorted({0, q // 2, q - 1}):
                c = discrepancy(a, q, start)
                check(c <= 3 * s + 1)
                discrepancy_fixtures += 1
                if c:
                    best_improvement = max(best_improvement, Q(q, 4) / c)

    # Exact finite nonautonomous telescoping: no quadrature is used here.
    for q in range(1, 9):
        for a in range(q):
            if gcd(a, q) != 1:
                continue
            for theta in map(Q, [-2, -1, 0, 1, 2]):
                delta, start, stop = Q(3, 58), 10, 10 + 2 * q + 1
                lhs = sum((f(a, q, n, theta, n * delta)
                           - mu(q, theta, n * delta)
                           for n in range(start + 1, stop + 1)), Q(0))
                rhs = v(a, q, start, stop, theta, (stop + 1) * delta)
                rhs -= sum((v(a, q, start, n, theta, (n + 1) * delta)
                            - v(a, q, start, n, theta, n * delta)
                            for n in range(start + 1, stop + 1)), Q(0))
                check(lhs == rhs)
                identity_fixtures += 1

    # Independent enclosures of both complete infinite quantities.
    complete_fixtures = []
    profiles = {}
    for q in range(1, 10):
        aa = sorted({a for a in [1, q // 2, q - 1] if 0 <= a < q and gcd(a, q) == 1})
        if q == 1:
            aa = [0]
        for a in aa:
            for theta in [Q(-1), Q(-1, 2), Q(0), Q(1, 2), Q(1)]:
                key = q, theta
                if key not in profiles:
                    profiles[key] = interval_profile(q, theta)
                il, iu = profiles[key]
                for n in [16, 64]:
                    for delta in [Q(1, 2 * n), Q(2, 4 * n - 1)]:
                        check((1 / (2 * delta)).__ceil__() == n)
                        x = Q(a, q) + theta * delta
                        lo, hi = interval_sum_tail(x, delta, n, 512 * n)
                        c = discrepancy(a, q, n)
                        a0 = n * delta
                        total = abs(theta + 1) + abs(theta)
                        bound = delta * (
                            c * (4 * total / (a0 + delta) + 1 / (a0 + delta)**2)
                            + total / (q * a0) + 1 / (4 * q * q * a0**2))
                        bound += (a0 - Q(1, 2)) / (q * q)
                        worst = max(abs(lo - iu), abs(hi - il))
                        check(worst <= bound)
                        complete_fixtures.append({
                            "a": a, "q": q, "theta": str(theta), "N": n,
                            "delta": str(delta), "C": str(c),
                            "enclosed_absolute_difference_upper": str(worst),
                            "proven_radius": str(bound)})

    result = {
        "status": "pass", "assertions": checks,
        "discrepancy_fixtures": discrepancy_fixtures,
        "greedy_block_fixtures": block_fixtures,
        "finite_signed_identity_fixtures": identity_fixtures,
        "complete_tail_fixtures": len(complete_fixtures),
        "maximum_observed_q_over_4C": str(best_improvement),
        "finite_scope": "q<=40 discrepancy; q<=8 signed telescoping; q<=9 complete tails",
        "not_verified": ["Lean/kernel", "original physical suppliers or roots", "all irrational endpoints"],
        "complete_tail_data": complete_fixtures}
    (HERE / "paired_rotation_review.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "complete_tail_data"}))


if __name__ == "__main__":
    main()
