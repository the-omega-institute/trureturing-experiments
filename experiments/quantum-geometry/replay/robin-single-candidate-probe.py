"""Certify the best single zero-extension reading on each depth-three candidate table."""

from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz


dictionary = run_path(str(Path(__file__).with_name("robin-ray-dictionaries.py")))
DEPTH = dictionary["DEPTH"]


def verify(addresses, best, expected_pair, tail_start, tail_pair):
    c = arb.const_euler().exp()
    h = arb(64).log()
    rows = {}
    for q in addresses:
        two_part = q & -q
        odd = fmpz(q // two_part)
        saturation = 2 * arb(odd.divisor_sigma(1)) / odd
        rows[q] = (arb(q).log() / h, saturation, saturation / (2 * two_part))

    def closest(k):
        # Subtract the same logarithm from all readings. Adjacent positive
        # interval gaps certify the entire ordering used at the winning k.
        rho = arb(64)**-k
        readings = [(c * ((x - DEPTH) / (k + DEPTH)).log1p() - sat + correction * rho, q)
                    for q, (x, sat, correction) in rows.items()]
        readings.sort(key=lambda row: float(row[0]))
        gaps = [(v - u, a, b) for (u, a), (v, b) in zip(readings, readings[1:])]
        return gaps

    gaps = closest(best)
    winner = next(gap for gap, a, b in gaps if {a, b} == set(expected_pair))
    assert winner > 0
    assert all(gap > winner for gap, a, b in gaps if {a, b} != set(expected_pair))

    def pair_bound(pair, first, last):
        # For fixed parents, the difference of their logarithms is monotone
        # in k, and 64^-k decreases. Enclose each at both endpoints, taking
        # the exact limits zero at infinity.
        x, sat, correction = rows[pair[0]]
        y, other_sat, other_correction = rows[pair[1]]
        delta = x - y
        lower_log = (delta / (first + y)).log1p()
        upper_log = arb(0) if last is None else (delta / (last + y)).log1p()
        upper_power = arb(0) if last is None else arb(64)**-last
        return abs(c * lower_log.union(upper_log) - sat + other_sat
                   + (correction - other_correction) * (arb(64)**-first).union(upper_power))

    assert pair_bound(tail_pair, tail_start, None) < winner
    pending = [(0, best - 1), (best + 1, tail_start - 1)]
    covered = 0
    while pending:
        first, last = pending.pop()
        mid = (first + last) // 2
        _, a, b = min(closest(mid), key=lambda gap: float(gap[0]))
        if pair_bound((a, b), first, last) < winner:
            covered += last - first + 1
        else:
            assert first < last, (first, a, b)
            pending.extend([(first, mid), (mid + 1, last)])
    assert covered == tail_start - 1
    print(f"{len(rows)} entries: unique k={best}, closest pair {expected_pair}, "
          f"radius {(winner / 2).str(22)}, infinite tail from {tail_start}")


def full_layer_example():
    u = 64**DEPTH
    k = 16 * u**2
    error = arb(2)**-(18 * DEPTH + 11)
    reading = arb(1751975086749379614379) / 2**65
    c = arb.const_euler().exp()
    h = arb(64).log()

    def smooth(q):
        return c * (k * h + arb(q).log()).log()

    q = 332640
    odd = fmpz(q // (q & -q))
    saturation = arb(1024) / 231
    assert 2 * odd.divisor_sigma(1) * 231 == 1024 * odd
    lower = smooth(u) - reading - error
    upper = smooth(2 * u) - reading + 2 * error
    assert upper - lower < arb(1) / (4 * u**2)
    assert lower < saturation < upper
    # The decaying correction is positive and smaller than the error on
    # the whole layer. Monotonicity rules out all parents on either side.
    assert smooth(q - 1) - saturation + error < reading - error
    assert smooth(q + 1) - saturation > reading + error
    # Bound 64^-k without writing the integer 64^k.
    correction_ceiling = saturation / (2 * (q & -q)) * arb(2)**-128
    assert 6 * k > 128 and 5 * DEPTH * arb(2)**-128 < error
    assert abs(smooth(q) - saturation - reading) + correction_ceiling < error
    print(f"Full layer: k={k}, 65 fractional bits, saturation 1024/231, parent {q}")


def main():
    ctx.prec = 192
    full_layer_example()
    eligible = dictionary["candidates"]()
    lower = dictionary["LOWER"]
    tight = set()
    for q in eligible:
        odd = fmpz(q // (q & -q))
        if 2 * odd.divisor_sigma(1) * lower.denominator >= odd * lower.numerator:
            tight.add(q)
    assert (len(tight), len(eligible)) == (54, 1024)
    verify(tight, 28, (467775, 460845), 512, (263340, 436590))
    verify(eligible, 694, (489510, 499905), 32768, (401310, 502740))


if __name__ == "__main__":
    main()
