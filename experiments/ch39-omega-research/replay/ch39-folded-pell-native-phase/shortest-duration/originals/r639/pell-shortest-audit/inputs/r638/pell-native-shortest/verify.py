"""Exact rational phase bounds and native run-length certificates for Books #8453."""
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

INPUT = Path(__file__).resolve().parent / "inputs"
PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"


def read(name):
    return json.loads((INPUT / name).read_bytes())


def log_bounds(x):
    """Bound the tail of the positive expansion for 2 atanh((x-1)/(x+1))."""
    t = (x - 1) / (x + 1)
    assert 0 <= t < 1
    partial = sum(2 * t ** k / k for k in range(1, 64, 2))
    tail = 2 * t ** 65 / (65 * (1 - t * t))
    return partial, partial + tail


def ceil(x):
    return -((-x.numerator) // x.denominator)


def grid_band(low, high, places=9):
    scale = 10 ** places
    return [int((scale * low) // 1), ceil(scale * high)]


def verify_row_constants():
    # All coefficients are upper bounds for 0 < eta <= a.
    a = F(1, 100)
    p_min = 1 - a / 2 - 2 * a * a
    q_over_eta = F(1, 2) + 2 * a
    k_over_eta = 1 / (2 - a)
    denom = 1 - k_over_eta * a ** 3
    assert q_over_eta / p_min < F(53, 100)
    assert (a + k_over_eta) / denom < F(52, 100)
    assert F(53, 100) * F(52, 100) < 1
    assert (2 + q_over_eta / 2) / p_min < 3
    assert (1 + 1 / (2 * (2 - a)) + k_over_eta * a ** 2 / 2) / denom < 2
    assert F(53, 100) * 2 + F(3, 2) < 3
    assert 2 / (1 - 2 * a * a) < 3
    assert 3 * a * a < 1
    # Error from the fraction kappa*t versus its leading term, then the log.
    log_remainder = k_over_eta ** 2 * a ** 2 / (2 * denom)
    assert 3 * k_over_eta + 1 / (8 * (2 - a)) + log_remainder < 3


def checked_upstream():
    for name, source in read("origins.json").items():
        assert sha256((INPUT / name).read_bytes()).hexdigest() == source["sha256"], name
    for name in ("R636-frontier", "C38-jets", "C39-jets", "C38-upper", "C39-upper",
                 "R637-C41-lower", "R637-C41-phase", "R637-C41-upper"):
        assert (INPUT / name / "exit").read_text().strip() == "0", name
    coefficients = {}
    winners = {}
    for degree in (38, 39, 41):
        key = f"P{degree}_low_to_high"
        if degree == 41:
            lower = read("R637-C41-lower.json")
            upper = read("R637-C41-upper.json")
        else:
            lower = read(f"C{degree}-jets/stdout")
            upper = read(f"C{degree}-upper/stdout")
            winners[degree] = lower[f"degree{degree}_classes"][0]["endings"]
        assert lower["model_commit"] == upper["model_commit"] == PIN
        values = tuple(map(F, lower[key]))
        upper_values = tuple(map(F, upper.get("evidence", upper)[key]))
        assert values == upper_values and len(values) == degree + 1
        coefficients[degree] = values
    assert coefficients[38] == coefficients[39][:39] == coefficients[41][:39]
    assert coefficients[39] == coefficients[41][:40]
    return winners


def attachments(graph, winners, identity):
    """Trace explicit lifts and verify their parity, suffix and signed reader."""
    result = {}
    for degree, endings in winners.items():
        result[degree] = {}
        for repeat in (degree - 5, degree - 4):
            word = [0] * 3 + [8] * repeat + [1, 37]
            end, rows = graph.trace(word, identity)
            assert end in graph.positive and rows[-(degree - 1):] in endings
            assert rows.count("2") == 1
            result[degree][len(word) % 2] = (word, rows)
        assert set(result[degree]) == {0, 1}
    return result


def lag(rows, entering):
    sign = {"0": 1, "1": -1, "2": 0}
    return sum(sign[a] * sign[b] for a, b in zip(entering + rows, rows))


def finite_cut(winners):
    eta = F(1, 2**30)
    h_low, h_high = log_bounds(F(4, 3))
    ell_low, ell_high = log_bounds((1 - eta / 2) / (1 - eta))
    delta_low, delta_high = log_bounds(1 + eta ** 2 / (4 * (1 - eta)))
    q = h_low // ell_high
    assert q == 617792545 and q * ell_high <= h_low < h_high < (q + 1) * ell_low
    theta_low, theta_high = h_low / ell_high - q, h_high / ell_low - q
    assert F(981427, 10**6) < theta_low <= theta_high < F(981428, 10**6)
    x_low, x_high = (h_low - q * ell_high) / delta_high, (h_high - q * ell_low) / delta_low
    x_floor = x_low // 1
    assert x_floor == x_high // 1 == 2107599940

    # Independently reproduce the R636 integer lower bound.
    slack = 5602 * eta
    original = ((h_low - 2801 * eta ** 2) / ell_high
                + (3 - delta_high / ell_low) * (theta_low - slack) * ell_low / delta_high)
    assert theta_high + slack < 1 and ceil(original) == 6940558754
    old = next(p for p in read("R636-frontier/stdout")["finite_word_length_probes"]
               if p["eta"] == str(eta))
    assert old["Q"] == q and old["n_minimum_integer"] == ceil(original)

    def upper(n, k):
        # Apply outward endpoints after reducing to k=Q or k=Q-1.
        assert 0 <= k <= n
        # m=(n-k)/3 and there are (2n+k)/3 sides.
        return (-h_low + k * ell_high + (n - k) * delta_high / 3
                + (2 * n + k) * eta ** 3 / 24 + 3 * n * eta ** 4)

    max_n = 7 / eta
    assert -h_high + (q + 1) * ell_low - max_n * (eta ** 3 / 8 + 3 * eta ** 4) > eta ** 2
    assert ell_low - delta_high / 3 + eta ** 3 / 24 > 0

    native = run_path(str(INPUT / "r623_audit.py"))
    identity = native["I2"]
    graph = native["Native"]((INPUT / "pinned.lean").read_text())
    a, f = [0, 10], [1, 26]
    assert graph.trace(a) == (identity, "00")
    assert graph.trace(f) == (identity, "10")
    entry, rows = graph.trace([11])
    assert rows == "2" and graph.trace(a, entry) == (entry, "22")
    assert graph.trace([16], entry) == (identity, "0")

    witnesses = []
    lifts = attachments(graph, winners, identity)
    for m, target, sharp_n in ((2107599934, eta ** 2, 6940592347),
                               (2107599938, eta ** 2 / 8, 6940592359)):
        n = q + 3 * m
        assert n == sharp_n and n * eta < 7
        assert upper(n, q - 1) < -target
        assert upper(n - 3, q) < -target
        previous_layer_point_upper = upper(n - 3, q) / eta ** 2
        for degree, by_parity in lifts.items():
            word, rows = by_parity[n % 2]
            remaining = m - 1
            clusters = [remaining] if remaining % 2 else [1, remaining - 1]
            assert all(count > 0 and count % 2 == 1 for count in clusters)
            free_sides = n - m - (len(word) - 1) - len(clusters)
            assert free_sides > 0 and free_sides % 2 == 0
            pairs = free_sides // 2
            fixed_lag = lag(rows, "0")
            nominal_low = -h_high + q * ell_low + m * delta_low
            nominal_high = -h_low + q * ell_high + m * delta_high
            # The clusters end in 0 and contribute zero adjacent-side lag.
            # Each A pair adds +2 and each F pair adds -2 from that inlet.
            full_lag = free_sides + fixed_lag
            switch = 0
            if target < eta ** 2:
                assert nominal_low + full_lag * eta ** 3 / 8 - 3 * n * eta ** 4 > eta ** 2 / 32
                assert nominal_high + (full_lag - 4 * pairs) * eta ** 3 / 8 + 3 * n * eta ** 4 < 0
                middle = (nominal_low + nominal_high) / 2 + full_lag * eta ** 3 / 8
                switch = (2 * middle / eta ** 3 + F(1, 2)) // 1
                assert 0 <= switch <= pairs
            chosen_lag = full_lag - 4 * switch
            low = nominal_low + chosen_lag * eta ** 3 / 8 - 3 * n * eta ** 4
            high = nominal_high + chosen_lag * eta ** 3 / 8 + 3 * n * eta ** 4
            assert -target < low <= high < target
            if target < eta ** 2:
                assert -20 * eta ** 3 < low <= high < 20 * eta ** 3
            witnesses.append({
                "degree": degree, "n": n, "m": m, "sides": n - m, "k": q,
                "cluster_centers": clusters, "A_pair_exponent": pairs - switch,
                "F_pair_exponent": switch, "attachment_addresses": word,
                "last_rows": rows[-(degree - 1):], "reader": "+B", "lag": chosen_lag,
                "phase_over_eta_squared_bounds_in_billionths": grid_band(low / eta**2, high / eta**2),
                "every_shorter_word_excluded_for_band": str(target),
                "previous_same_layer_phase_upper_in_billionths": ceil(10**9 * previous_layer_point_upper),
            })

    print(json.dumps({
        "model_commit": PIN, "reachable_products": len(graph.edges), "eta": str(eta),
        "Q": q, "theta_bounds_in_billionths": grid_band(theta_low, theta_high),
        "X_floor": x_floor,
        "X_bounds_after_subtracting_floor_in_billionths": grid_band(x_low - x_floor, x_high - x_floor),
        "R636_original_integer_lower_bound": ceil(original), "witnesses": witnesses,
        "R637_array_crosscheck_through_C41": True,
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    verify_row_constants()
    finite_cut(checked_upstream())
