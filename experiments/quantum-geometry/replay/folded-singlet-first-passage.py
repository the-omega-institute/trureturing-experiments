"""Exact replay of the folded sparse test's adaptive first-passage cap."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import accumulate, product
from math import comb
from pathlib import Path
from runpy import run_path
from sys import argv

CAP = 1404
LEVEL = Q(1, 100)
COIN = Q(51, 200)


def occupancy_weights(n, arrival, denominator):
    return [comb(n, k) * arrival**k * (denominator - arrival)**(n - k)
            for k in range(n + 1)]


def optimize(n, penalty):
    """Maximize power minus penalty times size over the sign-prefix rules."""
    tail0, tail1 = [
        list(reversed(list(accumulate(reversed(occupancy_weights(n, p, d))))))
        for p, d in ((4, 25), (1, 10))
    ]
    # Both prefix masses use denominator 100**n. Absence of a prefix
    # by the paid deadline contributes zero to its stopping value.
    powers3 = [3**a for a in range(n + 1)]
    powers7 = [7**a for a in range(n + 1)]
    children = [0] * (n + 2)
    thresholds = [1] * (n + 1)
    for k in range(n, 0, -1):
        scale1 = penalty.denominator * tail1[k] * 10**(n - k)
        cost0 = penalty.numerator * tail0[k] * 2**(2*n - k)
        scores = [scale1 * powers7[a] * powers3[k - a] - cost0 for a in range(k + 1)]
        advance = [children[a] + children[a + 1] for a in range(k + 1)]
        boundary = next((a for a in range(k + 1) if scores[a] > advance[a]), k + 1)
        assert all(scores[a] > advance[a] for a in range(boundary, k + 1))
        thresholds[k] = boundary
        children = [max(stop, go) for stop, go in zip(scores, advance, strict=True)]
    continuation = Q(sum(children), penalty.denominator * 100**n)
    return thresholds, max(1 - penalty, continuation)


def miss_probability(thresholds, arrival, arrival_den, positive, sign_den):
    """Average unabsorbed sign mass at the *final* occupancy."""
    n = len(thresholds) - 1
    counts = occupancy_weights(n, arrival, arrival_den)
    last = max((k for k in range(1, n + 1) if thresholds[k] <= k), default=0)
    live = [1]
    scale = sign_den**last
    numerator = counts[0] * scale
    for k in range(1, last + 1):
        negative = [(sign_den - positive) * weight for weight in live] + [0]
        plus = [0] + [positive * weight for weight in live]
        live = [a + b for a, b in zip(negative, plus, strict=True)][:thresholds[k]]
        scale //= sign_den
        numerator += counts[k] * sum(live) * scale
    numerator += sum(counts[last + 1:]) * sum(live)
    return Q(numerator, arrival_den**n * sign_den**last)


def score_law(registered, sectors):
    rows = registered["completed_quadrature_rows"](Q(16, 25), sectors)
    outcomes = (*product((1, -1), repeat=2), None)
    masses = {1: Q(0), -1: Q(0), 0: Q(0)}
    for basis, row in zip(("X", "Y"), rows, strict=True):
        assert sum(row) == 1 and min(row) >= 0
        for outcome, mass in zip(outcomes, row, strict=True):
            masses[registered["sparse_projection_score"](basis, outcome)] += mass / 2
    return tuple(masses.values())


def check_physical_fixtures():
    registered = run_path(str(Path(__file__).with_name("folded-singlet-herald-transport.py")))
    diagonal = ((1, 1, (0, 0)), (1, 1, (0, 0)))
    multiply, ideal = (registered[name] for name in ("multiply", "ideal_overlap"))
    anchor = (Q(47, 50), Q(-4, 50))
    assert (anchor[0] - 1)**2 + anchor[1]**2 == Q(1, 100)
    plus = multiply(ideal(1, 1), anchor)
    minus = multiply(ideal(1, -1), tuple(Q(9, 10)*part for part in anchor))
    assert plus == (Q(4, 5), Q(1, 2))
    assert minus == (Q(396, 625), Q(-1413, 2500))
    signal = ((Q(1, 2), 1, plus), (1, 1, minus))
    assert score_law(registered, diagonal) == (Q(2, 25), Q(2, 25), Q(21, 25))
    assert score_law(registered, signal) == (Q(7, 100), Q(3, 100), Q(9, 10))
    # A shared phase can satisfy relative calibration and hide the projection.
    phase = (Q(4, 5), Q(-3, 5))
    rotated = ((Q(1, 2), 1, multiply(ideal(1, 1), phase)),
               (1, 1, multiply(ideal(1, -1), phase)))
    assert score_law(registered, rotated) == (Q(1, 20), Q(1, 20), Q(9, 10))
    # Equal selected survivals 1/2 give an irrational amplitude on each
    # arm. The Born formula uses their rational product here.
    selected_survival = Q(1, 2)
    assert selected_survival**2 == Q(1, 4)
    assert Q(4, 25)*(2*selected_survival + 2) == Q(12, 25)
    q = Q(2, 25)*(2*selected_survival)
    w = Q(1, 2) + selected_survival*plus[1] / (2*selected_survival)
    assert (q, w) == (Q(2, 25), Q(3, 4))
    print("PASS registered endpoint laws and common-phase control")


def report(label, value, lower):
    scale = 10**12
    assert Q(lower, scale) < value < Q(lower + 1, scale)
    print(f"{label} in ({lower}, {lower + 1}) / {scale}")


def main():
    check_physical_fixtures()
    penalty = Q(1015336, 10**6)
    _, objective = optimize(1403, penalty)
    upper = objective + penalty * LEVEL
    assert upper < 1 - LEVEL
    report("1403 sign-prefix power upper bound", upper, 989959712400)

    permissive, relaxed_value = optimize(CAP, Q(1009117, 10**6))
    strict, strict_value = optimize(CAP, Q(1009119, 10**6))
    assert [(k, relaxed, hard)
            for k, (relaxed, hard) in enumerate(zip(permissive, strict, strict=True))
            if relaxed != hard] == [(125, 77, 78)]

    size0 = 1 - miss_probability(permissive, 4, 25, 1, 2)
    size1 = 1 - miss_probability(strict, 4, 25, 1, 2)
    miss0 = miss_probability(permissive, 1, 10, 7, 10)
    miss1 = miss_probability(strict, 1, 10, 7, 10)
    assert 1 - miss0 - Q(1009117, 10**6)*size0 == relaxed_value
    assert 1 - miss1 - Q(1009119, 10**6)*size1 == strict_value
    size = COIN*size0 + (1 - COIN)*size1
    miss = COIN*miss0 + (1 - COIN)*miss1
    assert size < LEVEL and miss < LEVEL
    report("1404 maximum conditional size", size, 9996832089)
    report("1404 maximum conditional miss", miss, 9996971775)
    worst = max(size, miss)
    report("1404 joint calibration failure allowance", (LEVEL - worst)/(1 - worst), 3058803)

    product_only_miss = (COIN * miss_probability(permissive, 2, 25, 3, 4)
                         + (1 - COIN) * miss_probability(strict, 2, 25, 3, 4))
    assert product_only_miss > LEVEL
    report("1404 product-only fixture miss", product_only_miss, 10946149548)

    for label, threshold, digest in (
        ("permissive", permissive, "e32289e87be0807f00a132418a687a59fd22af33d013318da265568ad3d6f2c7"),
        ("strict", strict, "ac8867e94cc0d7cde105d6bd1e835334fb04f32cabebdeb6e07ca18cc51665d8"),
    ):
        table = ",".join(map(str, threshold[1:]))
        assert sha256(table.encode("ascii")).hexdigest() == digest
        print(label, "thresholds SHA256", digest)
        if "--thresholds" in argv:
            print(label, "thresholds k=1..1404", table)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    main()
