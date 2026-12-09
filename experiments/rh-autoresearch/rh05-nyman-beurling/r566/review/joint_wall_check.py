"""Exact controls of distinct-convergent wall subtraction at a literal cutoff."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json
import sys

assert sys.version_info >= (3, 12)


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def harmonic(n):
    return sum((F(1, k) for k in range(1, n + 1)), F(0))


def stages(x, n):
    """At j the center is the j-digit convergent and xi=T^j(x)."""
    xi, nj, w = x, n, F(1)
    pm, p, qm, q = 1, 0, 0, 1
    j = 0
    while xi and nj:
        eta = n * w - nj
        assert 0 <= eta < 4
        yield j, F(p, q), q, F(qm, q), xi, nj, eta, w
        aj = floor(1 / xi)
        nj, w, xi = floor(nj * xi), w * xi, 1 / xi - aj
        pm, p, qm, q = p, aj * p + pm, q, aj * q + qm
        j += 1


def wall_mass(x, gap, n):
    total = F(0)
    owners = {}
    for k in range(1, n + 1):
        a, b = k * x, k * (x + gap)
        integers = range(floor(a) + 1, floor(b) + 1)
        assert len(integers) <= 1
        for m in integers:
            owners[k] = F(m, k)
            total += 2 * (b - m) / (gap * k * k)
    return total, owners


def check(x, gap):
    n = ceil(1 / (2 * gap))
    a = n * gap
    assert F(1, 2) <= a <= 1
    actual, walls = wall_mass(x, gap, n)
    predicted, assigned = F(0), {}
    tally = {"stages": 0, "active": 0, "small_xi_saturated": 0,
             "active_unsaturated": 0, "crossing_active": 0,
             "deep_active": 0, "all_phase_deep_active": 0,
             "moderate_phase_deep_active": 0, "all_phase_deep_saturated": 0}
    centers = set()
    for j, r, q, u, xi, nj, eta, w in stages(x, n):
        if not j % 2:
            continue
        assert r > x and r not in centers
        centers.add(r)
        rho = (r - x) / gap
        assert rho == xi * (nj + eta) / (a * q)
        assert w == 1 / (q * (1 + u * xi))
        m = n // q
        assert F(n, q) == (nj + eta) * (1 + u * xi)
        assert m >= nj >= 1
        hm = harmonic(m)
        assert hm >= harmonic(nj)
        b = F(2, q) * max(F(1) - rho, F(0))
        coefficient = max(w - b, F(0))
        assert 0 <= coefficient <= w
        tally["stages"] += 1
        if rho < 1:
            for k in range(q, n + 1, q):
                assert k not in assigned
                assert walls[k] == r
                assigned[k] = r
            predicted += b * hm
        if coefficient:
            tally["active"] += 1
            assert rho > F(1, 2)
            assert gap < 2 * xi / (q * q * (1 + 2 * u * xi))
            assert xi * (nj + eta) > a * q * (1 - 1 / (2 * (1 + u * xi)))
            assert xi * (nj + eta) > F(q, 4)
            assert nj * xi > F(q, 4) - 4 * xi
            assert floor(nj * xi) > F(q, 4) - 1 - 4 * xi
            if rho < 1:
                tally["crossing_active"] += 1
            if u * q >= 32:
                assert u < 1 and xi < 1
                assert q * u / (4 * (1 + u * xi)) > 4
                assert nj * xi > F(q, 4) > 1
                assert floor(nj * xi) >= q // 4
                tally["all_phase_deep_active"] += 1
                if xi >= F(1, 16):
                    tally["moderate_phase_deep_active"] += 1
        if u * q >= 32 and nj * xi < 1:
            assert coefficient == 0
            tally["all_phase_deep_saturated"] += 1
        if nj * xi < 1 and xi < F(1, 16) and q >= 5:
            assert rho < 2 * (1 + 4 * xi) / q <= F(1, 2)
            assert coefficient == 0
            tally["small_xi_saturated"] += 1
        if coefficient and xi < F(1, 16) and q >= 5:
            assert nj * xi >= 1
            tally["active_unsaturated"] += 1
            if u * q >= 17:
                assert q * u / (4 * (1 + u * xi)) > 4
                assert nj * xi > F(q, 4)
                assert floor(nj * xi) >= q // 4
                tally["deep_active"] += 1
    assert predicted <= actual
    return tally


def from_cf(digits):
    v = F(digits[-1])
    for digit in reversed(digits[:-1]):
        v = digit + 1 / v
    return v


def main():
    totals = {"fixtures": 0, "stages": 0, "active": 0,
              "small_xi_saturated": 0, "active_unsaturated": 0,
              "crossing_active": 0, "deep_active": 0,
              "all_phase_deep_active": 0, "moderate_phase_deep_active": 0,
              "all_phase_deep_saturated": 0}
    inputs = sorted({F(p, d) for d in range(2, 20) for p in range(1, d)})
    for x in inputs:
        for n in [1, 2, 3, 7, 16, 33]:
            gaps = [F(1, 2 * n)]
            if n > 1:
                gaps.append((F(1, 2 * n) + F(1, 2 * (n - 1))) / 2)
            for gap in gaps:
                assert ceil(1 / (2 * gap)) == n
                tally = check(x, gap)
                totals["fixtures"] += 1
                for key, value in tally.items():
                    totals[key] += value
    for digit in [17, 33, 65]:
        x = from_cf([0, 1, 1, 2, digit, 2])
        for n in [digit, 3 * digit, 5 * digit, 10 * digit, 20 * digit]:
            tally = check(x, F(1, 2 * n))
            totals["fixtures"] += 1
            for key, value in tally.items():
                totals[key] += value
    assert totals["small_xi_saturated"] > 0
    assert totals["active_unsaturated"] > 0
    assert totals["crossing_active"] > 0
    for n in [6800, 13600]:
        tally = check(from_cf([0, 1, 1, 2, 3, 2, 17, 2]), F(1, 2 * n))
        totals["fixtures"] += 1
        for key, value in tally.items():
            totals[key] += value
    assert totals["deep_active"] > 0
    for n in [280, 20000]:
        tally = check(from_cf([0, 1, 1, 2, 3, 2, 1, 2, 1, 2]), F(1, 2 * n))
        totals["fixtures"] += 1
        for key, value in tally.items():
            totals[key] += value
    assert totals["all_phase_deep_active"] > 0
    assert totals["moderate_phase_deep_active"] > 0
    assert totals["all_phase_deep_saturated"] > 0
    # Test the coarse a<=1 boundary separately: a left-open interval
    # of length exactly one still contains only one integer.
    assert len(range(floor(F(1, 3)) + 1, floor(F(4, 3)) + 1)) == 1
    path = Path(__file__)
    inherited = path.parent.parent.parent / "r564" / "parity_cutoff.json"
    physical = json.loads(inherited.read_text())["physical"]
    q2767, q2766 = map(int, physical["full_prefix_denominators"])
    assert q2767 > q2766 >= 32
    qmin2769 = 2 * q2767 + q2766
    downstream_min = qmin2769 // 4
    assert downstream_min > 5857 * 10**1421
    result = {"source_sha256": sha256(path.read_bytes()).hexdigest(),
              "arithmetic": "exact rational", "result": "passed", **totals,
              "input_sha256": sha256(inherited.read_bytes()).hexdigest(),
              "qmin2769": str(qmin2769),
              "original_downstream_integer_min": str(downstream_min),
              "original_downstream_min_bits": downstream_min.bit_length()}
    path.with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
