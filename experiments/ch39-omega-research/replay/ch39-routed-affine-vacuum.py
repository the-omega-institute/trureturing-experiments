#!/usr/bin/env python3
"""Certify the neutral and quadratic affine projections of the routed Wilson trace."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import comb, gcd
from pathlib import Path
from runpy import run_path

BASELINE = "ch39-finite-routed-wilson-trace.py"
BASELINE_SHA256 = "172df6849f70abccbaf823113bfd0e31db5d6df22e68b6914c7eeaf5e3f218d9"
M, N, P = 609, 12789, 29


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def ramanujan(order, character):
    # Add the primitive-root sums of all divisor orders to recover the sum
    # over all roots. That total is either order or zero by orthogonality.
    primitive = {}
    for d in divisors(order):
        primitive[d] = (d if character % d == 0 else 0) - sum(
            value for e, value in primitive.items() if d % e == 0
        )
    return primitive[order]


def small_model(p, copies, roles):
    group_order = p - 1
    generator = next(g for g in range(2, p)
                     if len({pow(g, k, p) for k in range(group_order)}) == group_order)
    multipliers = [pow(generator, k, p) for k in range(group_order)]
    routes = [(0, *tail) for tail in product(range(p), repeat=2 * copies - 1)]
    columns = list(product(roles, repeat=copies))
    columns = [tuple(column.count(role) for role in range(3)) for column in columns]
    b = len(columns)

    # Each basis label of a column is separate, including labels with equal charges.
    def charge(route, shell):
        return tuple(tuple(sum(columns[shell[sink]][role]
                               for sink in route[start:start + copies])
                           for role in range(3))
                     for start in (0, copies))

    def orbit(route, shell):
        for multiplier in multipliers:
            yield (tuple(multiplier * sink % p for sink in route),
                   tuple(shell[pow(multiplier, -1, p) * sink % p] for sink in range(p)))

    seen = set()
    cycles = defaultdict(Counter)
    for route in routes:
        for shell in product(range(b), repeat=p):
            if (route, shell) not in seen:
                states = set(orbit(route, shell))
                seen.update(states)
                cycles[charge(route, shell)][len(states)] += 1

    one = Counter(charge((0,) * (2 * copies), (label,) * p) for label in range(b))
    full, projected = Counter(), (Counter(), Counter())
    corrections = [sum(ramanujan(d, j) * b**(group_order // d)
                       for d in divisors(group_order)[1:])
                   for j in (0, group_order // 2)]
    for readout, counts in cycles.items():
        unprojected = sum(length * count for length, count in counts.items())
        score = sum(source[0] for source in readout)
        full[score] += unprojected
        for j in range(group_order):
            observed = sum(count for length, count in counts.items() if j * length % group_order == 0)
            expected = unprojected + one[readout] * sum(
                ramanujan(d, j) * b**(group_order // d) for d in divisors(group_order)[1:]
            )
            require(group_order * observed == expected, f"p={p}, joint block character {j}")
            if j in (0, group_order // 2):
                projected[int(j != 0)][score] += observed

    identity = p**(2 * copies - 1) * b**p
    require(len(seen) == identity == sum(full.values()), f"p={p}, translation denominator")
    one_polynomial = Counter()
    for readout, count in one.items():
        one_polynomial[sum(source[0] for source in readout)] += count
    for k, correction in enumerate(corrections):
        dimension = sum(projected[k].values())
        require(group_order * dimension == identity + b * correction, f"p={p}, character denominator")
        for score in full:
            # Compare each coefficient of the normalized common-angle trace.
            eta = F(b * correction, identity)
            mixed = (F(full[score], identity) + eta * F(one_polynomial[score], b)) / (1 + eta)
            require(F(projected[k][score], dimension) == mixed, f"p={p}, coefficient {score}")
    print(f"p={p} M={copies}: {identity} states, {len(cycles)} joint blocks, "
          f"dim(W_0),dim(W_quadratic)={tuple(sum(poly.values()) for poly in projected)}", flush=True)


def full_counts():
    b = 19**M
    k0 = b**14 + 2 * b**7 + 6 * b**4 + 6 * b**2 + 12 * b
    k14 = b**14 - 2 * b**7 + 6 * b**4 + 6 * b**2 - 12 * b
    for j, k in ((0, k0), (14, k14)):
        require(k == sum(ramanujan(d, j) * b**(28 // d) for d in divisors(28)[1:]),
                f"Ramanujan sum for K_{j}")
    require(0 < k14 < k0 < 27 * b**14, "both corrections are positive")
    delta = F(27, b**14)
    require(delta < F(1, 10**10901), "strict relative error bound")

    orders = divisors(28)
    identity = pow(P, N - 1, 56) * pow(b, P, 56) % 56
    # With the first mark at zero, require every one of k other used sinks
    # to be hit. The remaining marks may also visit zero.
    max_charge = 0
    for k in range(P):
        routes = sum((-1)**i * comb(k, i) * pow(k + 1 - i, N - 1, 56) for i in range(k + 1))
        max_charge += comb(P - 1, k) * routes * pow(7, M * (k + 1), 56) * pow(b, P - 1 - k, 56)
    full = [identity] + [pow(b, 1 + 28 // d, 56) for d in orders[1:]]
    highest = [max_charge % 56] + [(pow(7, M, 56) * pow(b, 28 // d, 56)) % 56 for d in orders[1:]]
    for traces in (full, highest):
        remainders = [sum(ramanujan(d, j) * trace for d, trace in zip(orders, traces, strict=True)) % 56
                      for j in range(28)]
        require(remainders == [28 if j == 14 else 0 for j in range(28)], "modulo 56 parity")
    print(f"609 model: trace residues mod 56 {full}, maximal charge {highest}; only j=14 odd", flush=True)
    return delta


def check_circle(source, delta):
    ball, ctx = source["ball"], source["ctx"]
    ctx.prec, ctx.threads = 160, 1
    stiffness = source["matter_bounds"]()
    source["check_circle"](stiffness)
    lam, pi = source["LAMBDA"], source["arb"].pi()
    require(3 * F(22, 7) * lam < F("5e-7"), "uniform H' error coefficient")
    require(45 * F(22, 7)**2 * N / 4 + 3 * F(22, 7)**2 * lam < 1_500_000,
            "uniform H'' error coefficient")
    require(F("5e-7") * delta < F("1e-14") and 1_500_000 * delta < F(".0001"),
            "endpoint and curvature reserves")
    for angle, sign, reserve in zip(source["ANGLES"], (-1, 1), ("7.1e-13", "6.1e-13"), strict=True):
        slope = source["derivative"](angle, source["at_609"](angle)[1], stiffness)
        require(sign * slope > ball(reserve), f"endpoint margin at {angle}")
    require(F("5e-7") / F("2.3048") < F("2.2e-7"), "angular displacement coefficient")

    energy_scale = (lam * 10**9)**2
    energy_error = energy_scale * delta / N
    require(2 * energy_error < F("1e-6"), "uniform scaled energy comparison reserve")
    middle = sum(source["ANGLES"]) / 2
    at_609 = source["at_609"]
    trial = ball(source["STIFFNESS"][1] * middle**2 / 2) - ball(energy_scale) * at_609(middle)[0]
    require(trial < -ball("1e-6"), f"negative trial energy with reserve: {trial}")
    top = F("17.25")
    chord_error = F("1e-14")
    require((2 / ball(lam)) * (pi * ball(top / 10**9))**3 / 6 < ball(chord_error),
            "uniform sine-chord deviation")

    def log_trace(angle):
        if angle == 0:
            return ball(0)
        if angle in (F("6.85"), F("6.95")):
            return at_609(angle, curvature=True)[0]
        return at_609(angle)[0]

    def exclude(a, b, depth=0):
        k_a, k_b = log_trace(a), log_trace(b)
        slope = ball(energy_scale / (b - a)) * (k_b - k_a)
        intercept = ball(energy_scale) * (k_a + ball(chord_error)) - slope * ball(a)
        stiffness_lo = ball(source["STIFFNESS"][0])
        vertex = slope / stiffness_lo
        location = ball(a) if vertex < ball(a) else ball(b) if vertex > ball(b) else vertex
        lower = stiffness_lo * location**2 / 2 - slope * location - intercept
        if lower - trial > ball("1e-6"):
            return 1
        require(depth < 8, f"uniform energy reserve unresolved on [{a},{b}]")
        mid = (a + b) / 2
        return exclude(a, mid, depth + 1) + exclude(mid, b, depth + 1)

    cells = 0
    for edges in (("0", "3", "5", "6", "6.5", "6.72", "6.81", "6.85"),
                  ("6.95", "7", "7.09", "7.25", "7.6", "8.25", "9.5", "12", "17.25")):
        knots = tuple(map(F, edges))
        cells += sum(exclude(a, b) for a, b in zip(knots[:-1], knots[1:], strict=True))
    print(f"{cells} exterior cells: scaled energy reserve > 1e-6; "
          "projected H'' > 2.3048 and both endpoint signs persist", flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=("integer", "circle", "flow"))
    args = parser.parse_args()
    delta = full_counts()
    if args.only in (None, "integer"):
        small_model(3, 2, (0, 1, 2))
        small_model(5, 1, (0, 1, 1, 2, 2))
        small_model(7, 1, (0, 1, 2))
    if args.only != "integer":
        path = Path(__file__).with_name(BASELINE)
        require(sha256(path.read_bytes()).hexdigest() == BASELINE_SHA256, "pinned Wilson trace source")
        source = run_path(str(path))
        require(source["SENDERS"] * M == N and source["RECEIVERS"] == P, "published model parameters")
        if args.only in (None, "circle"):
            check_circle(source, delta)
        if args.only in (None, "flow"):
            source["ctx"].prec, source["ctx"].threads = 160, 1
            source["check_flow"]()


if __name__ == "__main__":
    main()
