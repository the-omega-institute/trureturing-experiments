"""Replay exact minimax approximation on the full band-limited short window."""

from math import asin, atan, exp, expm1, fsum, pi, sin
from pathlib import Path
from random import Random
from runpy import run_path

survival = run_path(str(Path(__file__).with_name("ch39-survival-bandwidth.py")))["survival"]


def target(alpha, x):
    return -expm1(-alpha*x)


def defect(x):
    return 2*sin(x/2)**2


def bisect_root(function, lower, upper):
    initial_sign = function(lower) > 0
    for _ in range(64):
        middle = (lower+upper)/2
        if (function(middle) > 0) == initial_sign:
            lower = middle
        else:
            upper = middle
    return (lower+upper)/2


def extrema(alpha, h, p):
    """Return (time, signed error) for the maximum and minimum of A - pD."""
    def derivative(x):
        # At the right endpoint π the mathematical sine is exactly zero.
        return alpha*exp(-alpha*x) - (0 if x == pi else p*sin(x))

    points = [0.0, h]
    turning = min(h, pi/2+atan(alpha))
    if derivative(turning) < 0:
        points.append(bisect_root(derivative, 0.0, turning))
        if turning < h and derivative(h) > 0:
            points.append(bisect_root(derivative, turning, h))
    values = [(x, target(alpha, x)-p*defect(x)) for x in points]
    return max(values, key=lambda item: item[1]), min(values, key=lambda item: item[1])


def minimize(alpha, h, cap=1.0):
    positive, negative = extrema(alpha, h, cap)
    if positive[1] >= -negative[1]:
        return cap, positive, negative

    def imbalance(p):
        upper, lower = extrema(alpha, h, p)
        return upper[1]+lower[1]

    p = bisect_root(imbalance, 0.0, cap)
    positive, negative = extrema(alpha, h, p)
    return p, positive, negative


def check_windows():
    rng = Random(3901)
    tolerance = 1e-13
    branch_counts = [0, 0]
    spectra_checked = 0
    for alpha in (1e-5, 0.002, 0.05, 0.2, 1, 5, 50):
        for h in (0.001, 0.02, 0.2, 0.8, 1.4, pi/2, 2.4, pi):
            p, (s, positive), (t, negative) = minimize(alpha, h)
            error = max(positive, -negative)
            assert 0 < p <= 1 and error > 0
            branch_counts[p == 1] += 1
            if p < 1:
                assert 0 < s < t <= h
                assert abs(positive+negative) < tolerance
                assert p > target(alpha, h)/defect(h)

            # Evaluate the dual expression separately on a grid containing the
            # extrema. Either a single cap or an ordered pair certifies equality.
            grid = sorted(set([h*k/80 for k in range(1, 81)] + [s, t]) - {0.0})
            pairs = [(target(alpha, x), defect(x)) for x in grid]
            cap_bound = max(a-d for a, d in pairs)
            pair_bound = max((a_s*d_t-a_t*d_s)/(d_s+d_t)
                             for i, (a_s, d_s) in enumerate(pairs)
                             for a_t, d_t in pairs[i+1:])
            assert abs(max(cap_bound, pair_bound)-error) < tolerance

            # Check the closed spectrum at the extrema and along the window.
            edge_weights = (p/2, 1-p, p/2)
            edge_frequencies = (-1, 0, 1)
            edge_error = max(abs(survival(edge_weights, edge_frequencies, x)
                                 - exp(-alpha*x)) for x in grid)
            assert abs(edge_error-error) < tolerance
            assert all(abs(target(alpha, h*k/400)-p*defect(h*k/400))
                       <= error+tolerance for k in range(401))

            # Check arbitrary, including asymmetric, finite spectra and their
            # normalized loss monotonicity independently of the edge solver.
            for n in (1, 2, 3, 7, 16, 41):
                for _ in range(8):
                    raw = [rng.random() for _ in range(n)]
                    normalizer = fsum(raw)
                    weights = [w/normalizer for w in raw]
                    frequencies = [rng.uniform(-1, 1) for _ in range(n)]
                    ratios = [fsum(w*defect(v*x) for w, v in zip(weights, frequencies))
                              / defect(x) for x in grid]
                    assert all(a <= b+tolerance for a, b in zip(ratios, ratios[1:]))
                    test_error = max(abs(survival(weights, frequencies, x)-exp(-alpha*x))
                                     for x in (s, t))
                    assert test_error+tolerance >= error
                    spectra_checked += 1

    assert min(branch_counts) > 0
    print(f"{branch_counts[0]} balanced and {branch_counts[1]} saturated windows verified.")
    print(f"{spectra_checked} arbitrary finite spectra satisfy the ordered-ratio and minimax bounds.")


def check_weak_rate():
    s_linear = asin(2/pi)
    t_linear = pi-s_linear
    coefficient = s_linear-(pi/2)*defect(s_linear)
    assert abs(t_linear-(pi/2)*defect(t_linear)+coefficient) < 1e-14
    print(f"Linear-limit witness times {s_linear:.12f}, {t_linear:.12f}.")
    print(f"Linear-limit coefficient {coefficient:.12f}.")
    print("a/B          p/(a/B)          E/(a/B)          positive time    negative time")
    for alpha in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
        p, (s, positive), (t, negative) = minimize(alpha, pi)
        error = max(positive, -negative)
        remainder = alpha**2*pi**2/2
        assert abs(error-alpha*coefficient) <= remainder
        assert abs(p-alpha*pi/2) <= 2*remainder/min(defect(s_linear), defect(t_linear))
        print(f"{alpha:<12g} {p/alpha:<16.12g} {error/alpha:<16.12g} {s:<16.12g} {t:.12g}")


def check_long_window():
    # At x=2π the edge phases have returned, but the interior phases ±1/2 have not.
    h = 2*pi
    print("a/B          best edge error     interior-spectrum upper bound")
    for alpha in (0.001, 0.1, 1, 10):
        edge_error = target(alpha, h)
        p = edge_error/4
        weights = (p/2, 1-p, p/2)
        frequencies = (-0.5, 0, 0.5)
        bound = max(target(alpha, pi), edge_error-p, 2*p)
        sampled_error = max(abs(survival(weights, frequencies, h*k/1000)-exp(-alpha*h*k/1000))
                            for k in range(1001))
        assert bound < edge_error
        assert sampled_error <= bound+1e-13
        print(f"{alpha:<12g} {edge_error:<22.17g} {bound:.17g}")


if __name__ == "__main__":
    check_windows()
    check_weak_rate()
    check_long_window()
