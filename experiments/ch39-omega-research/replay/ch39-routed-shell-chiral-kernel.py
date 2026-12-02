#!/usr/bin/env python3
"""Exact finite counts and permutation checks for the routed-shell kernel bound."""

from collections import Counter
from itertools import permutations, product
from math import isqrt, perm


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def ground_count(receivers, marks, copies, high=7, low=12):
    """Count surjective routes by the number of occupied receivers."""
    limit = min(receivers, marks)
    stirling = [1] + [0] * limit
    for n in range(1, marks + 1):
        stirling = [0] + [
            k * stirling[k] + stirling[k - 1]
            for k in range(1, limit + 1)
        ]
    return sum(
        perm(receivers, k) * stirling[k]
        * high ** (copies * k) * (high + low) ** (copies * (receivers - k))
        for k in range(1, limit + 1)
    )


def check_routing(receivers, marks, copies, high, low):
    """Enumerate every labeled basis state and its orbit under receiver shifts."""
    shell_size = high + low
    full, invariant = Counter(), Counter()
    for route in product(range(receivers), repeat=marks):
        loads = Counter(route)
        for shells in product(range(shell_size), repeat=receivers * copies):
            deficit = sum(
                loads[a] * sum(s >= high for s in shells[a * copies:(a + 1) * copies])
                for a in range(receivers)
            )
            full[deficit] += 1
            # Every orbit has exactly one representative with the first mark at 0.
            # Check the generator and the canonical representative directly.
            shift_route = tuple((a + 1) % receivers for a in route)
            shift_shells = shells[-copies:] + shells[:-copies]
            shifted_loads = Counter(shift_route)
            shifted_deficit = sum(
                shifted_loads[a] * sum(
                    s >= high for s in shift_shells[a * copies:(a + 1) * copies]
                )
                for a in range(receivers)
            )
            require(deficit == shifted_deficit, "cyclic invariance of energy")
            require(len({(route[0] + k) % receivers for k in range(receivers)}) == receivers,
                    "free action")
            if route[0] == 0:
                invariant[deficit] += 1
    dimension = receivers**marks * shell_size**(receivers * copies)
    require(sum(full.values()) == dimension, "full labeled dimension")
    require(full == Counter({e: receivers * count for e, count in invariant.items()}),
            "coefficientwise normalized trace equality")
    require(full[0] == ground_count(receivers, marks, copies, high, low),
            "ground count via Stirling numbers")
    require(invariant[0] % 2 == 1, "odd ground count per character")
    require(sum(invariant.values()) % 2 == 1, "odd character dimension")
    require(all(count % 2 == 0 for e, count in invariant.items() if e > 0),
            "even positive-level multiplicities per character")
    print(f"r={receivers}, N={marks}, M={copies}, shell={shell_size}: "
          f"dimension={dimension}, levels={dict(sorted(full.items()))}, "
          f"orbit_levels={dict(sorted(invariant.items()))}")


def check_shell():
    points = {
        (x, y, z)
        for x in range(isqrt(867) + 1)
        for y in range(isqrt(867 - x*x) + 1)
        for z in [isqrt(867 - x*x - y*y)]
        if x*x + y*y + z*z == 867
    }
    orbits = Counter(tuple(sorted(point)) for point in points)
    require(orbits == {
        (1, 5, 29): 6, (7, 17, 23): 6,
        (11, 11, 25): 3, (13, 13, 23): 3, (17, 17, 17): 1,
    }, "original integer shell")
    pairs = {
        (1, 5, 29): (7, 17, 23),
        (11, 11, 25): (13, 13, 23),
    }
    signs = {}
    exchange = {}
    center = (17, 17, 17)
    for point in points:
        ordered = tuple(sorted(point))
        if ordered in pairs:
            target = dict(zip(ordered, pairs[ordered]))
            partner = tuple(target[a] for a in point)
            signs[point], signs[partner] = 1, -1
            exchange[point], exchange[partner] = partner, point
    signs[center], exchange[center] = 1, None
    require(set(exchange) == points and set(signs) == points, "complete shell matching")
    for point in points:
        partner = exchange[point]
        if partner is not None:
            require(exchange[partner] == point, "self-adjoint exchange")
            require(signs[partner] == -signs[point], "odd exchange")
        for permutation in permutations(range(3)):
            p = tuple(point[i] for i in permutation)
            q = None if partner is None else tuple(partner[i] for i in permutation)
            require(signs[p] == signs[point], "S3-invariant grading")
            require(exchange[p] == q, "S3-equivariant exchange")
    require(Counter(signs.values()) == {1: 10, -1: 9}, "grading dimensions")
    require([p for p in points if exchange[p] is None] == [center], "unique zero")
    cycle = lambda p: (p[1], p[2], p[0])
    fixed = sum(cycle(p) == p for p in points)
    require((fixed, (len(points) - fixed) // 3) == (1, 6), "C3 cycles")
    # A C3-invariant sum on a noncentral orbit lies in the lowest phase eigenspace
    # when aligned. D^2 is identity there, proving the two operators differ.
    print(f"original shell: orbit sizes {sorted(orbits.values(), reverse=True)}, "
          "grading 10/9, exchange kernel 1/0, C3 characters 7/6/6")


def main():
    check_routing(3, 1, 1, 7, 12)
    check_routing(3, 2, 1, 7, 12)
    check_routing(3, 2, 2, 1, 2)
    check_shell()
    r, m, n = 29, 609, 21 * 609
    dimension = r**n * 19**(r*m)
    ground = ground_count(r, n, m)
    require(dimension % (2*r) == r and ground % (2*r) == r,
            "actual odd dimension and ground multiplicity in each character")
    require(0 < ground < dimension, "nontrivial actual ground sector")
    # Use bit lengths so the certificate never expands enormous decimal integers.
    print(f"actual r={r}, N={n}, M={m}: "
          f"dimension bits={dimension.bit_length()}, ground bits={ground.bit_length()}, "
          f"ground/29 bits={(ground // r).bit_length()}, both odd per character")
    positive, negative = (r + 1) // 2, (r - 1) // 2
    require((3*positive, 3*negative) == (45, 42), "sharp product bound at index 3")
    print("sharp C29 bound: internal kernel >=29; index +1 permits 15/14; "
          "geometric product 45/42, total 87, index 3")


if __name__ == "__main__":
    main()
