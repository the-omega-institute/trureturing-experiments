"""Exact-rational and Arb replay for the first compact prime bands of F12 and F15."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from math import ceil, floor, isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

PIN = "56267a6cfc30d583398329e3e0e51466668602b1"
DIGESTS = {
    "ch39-prime-weighted-spectral-rank.py": "b35e98969222e8e9592fdca4fdc4f04e242750060002804a879bac7eebb728fa",
    "ch39-prime-weighted-arc-characters.py": "aeb2d2db08ca59c7572916f89070b48156a41d079d7f9ee79d7f4156e641daa3",
    "ch39-integer-wilson-prime-bands.py": "4339a70bf667fc38eca20bacc4a81aea019161fd7ed4a63798410070c6b63708",
}
CAP = Q(1, 512)
SCALE = 10**12
LIMIT = 1024
EXPECTED = ((17, -1, 1, 19), (18, 1, 0, 41), (16, 2, 2, 541), (18, 2, 2, 607))


def determinant(left, right):
    return left[0]*right[1] - left[1]*right[0]


def prime_base(n):
    divisor = next((k for k in range(2, isqrt(n)+1) if n % k == 0), n)
    while n % divisor == 0:
        n //= divisor
    return divisor if n == 1 else None


def rational_hits(frequency, coefficients, channels):
    plus, times, absolute = (frequency[name] for name in ("plus", "times", "absolute"))
    theta = [frequency["arc"](d, bits=76, terms=44) for d in (244, 724, 804)]
    a, b = [plus(t, times(-1, theta[0])) for t in theta[1:]]
    log_unit = frequency["log_unit"]

    def logn(n):
        k = n.bit_length()-1
        return plus(times(k, log_unit(Q(2))), log_unit(Q(n, 1 << k)))

    powers = {n: prime_base(n) for n in range(2, LIMIT+1) if frequency["prime_power"](n)}
    assert all(p is not None for p in powers.values())
    log_powers = {n: logn(n) for n in powers}
    hits, central, negative = {}, [], []
    for m, (u, v) in product(channels, coefficients):
        center = plus(logn(m), plus(times(2*u, a), times(2*v, b)))
        folded = absolute(center)
        assert CAP < folded[0] and folded[1]+CAP < log_powers[LIMIT][0]
        sign = 1 if center[0] > 0 else -1
        if sign == -1:
            negative.append((m, u, v))
        for n, logq in log_powers.items():
            for mirror in (-1, 1):
                if (u, v) == (0, 0) and n == m and mirror == 1:
                    central.append(m)
                    continue
                gap = absolute(plus(times(mirror, logq), times(-1, center)))
                assert gap[0] > 0
                if gap[0] <= CAP:
                    assert gap[1] < CAP
                    key = m, u, v, n
                    assert mirror == sign and key not in hits
                    hits[key] = gap
    assert central == [16, 17]
    order = sorted(hits, key=hits.get)
    assert tuple(order) == EXPECTED
    assert all(hits[left][1] < hits[right][0] for left, right in zip(order, order[1:]))
    return hits, powers, negative


def arb_hits(coefficients, channels, ball):
    theta = [(1-arb(d)/1734).acos() for d in (244, 724, 804)]
    a, b = [t-theta[0] for t in theta[1:]]
    # Sieve primes, then generate powers. The rational path instead factors integers.
    primes = [False, False] + [True]*(LIMIT-1)
    powers = {}
    for p in range(2, LIMIT+1):
        if primes[p]:
            for multiple in range(p*p, LIMIT+1, p):
                primes[multiple] = False
            n = p
            while n <= LIMIT:
                assert n not in powers
                powers[n] = p
                n *= p
    log_powers = {n: arb(n).log() for n in powers}
    hits, centers = {}, {}
    for m, (u, v) in product(channels, coefficients):
        center = arb(m).log()+2*(u*a+v*b)
        centers[m, u, v] = center
        assert abs(center) > ball(CAP) and abs(center)+ball(CAP) < log_powers[LIMIT]
        for n, logq in log_powers.items():
            if (u, v) == (0, 0) and n == m:
                continue
            gap = abs(abs(center)-logq)
            assert gap > 0
            if not gap > ball(CAP):
                assert gap < ball(CAP)
                hits[m, u, v, n] = gap
    return hits, powers, centers, a, b


def spline(gap, bandwidth):
    ratio = gap/bandwidth
    if ratio > 1:
        return arb(0)
    assert ratio < 1
    if ratio > arb(1)/2:
        return 2*(1-ratio)**3
    assert ratio < arb(1)/2
    return 1-6*ratio**2+6*ratio**3


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    ctx.prec = 192
    ctx.threads = 1
    for filename, digest in DIGESTS.items():
        path = Path(__file__).with_name(filename)
        assert sha256(path.read_bytes()).hexdigest() == digest, path.name
    rank, published, frequency = [
        run_path(str(Path(__file__).with_name(name))) for name in DIGESTS
    ]
    s = published["SHAPE"]
    channels = rank["CHANNELS"]
    assert channels == (16, 17, 18) and rank["PLAQUETTES"] == ((1, 2), (1, 5))
    coefficients = rank["harmonics"](frequency["harmonics"], s)
    assert len(coefficients) == 25 and all(col[1] != 0 for col in coefficients.values())
    ball, bounds = published["ball"], published["grid_bounds"]

    exact, powers, negative = rational_hits(frequency, coefficients, channels)
    gaps, arb_powers, centers, a, b = arb_hits(coefficients, channels, ball)
    assert len(powers) == 198 and powers == arb_powers and exact.keys() == gaps.keys()
    assert negative == [(m, -2, -2) for m in channels]
    assert all(ball(lo) < gaps[key] < ball(hi) for key, (lo, hi) in exact.items())
    assert all(gaps[left] < gaps[right] for left, right in zip(EXPECTED, EXPECTED[1:]))
    assert 2*gaps[EXPECTED[0]] < gaps[EXPECTED[1]]

    # Verify the reused closed forms against the actual quaternion words on both rows.
    for height in (arb(0), arb(3)/7, arb(31)/8, arb(127)/3):
        rank["check_plaquettes"](published, height, a, b, ball(s))
        loop_values = rank["loop_actions"]((height*a).sin()**2, (height*b).sin()**2, ball(s))
        for row, loop_value in enumerate(loop_values):
            fourier = sum(ball(col[row])*(2*(u*a+v*b)*height).cos()
                          for (u, v), col in coefficients.items())
            assert fourier.overlaps(loop_value)

    c = coefficients[0, 0]
    v, w, k, k_again = [coefficients[u, v] for _, u, v, _ in EXPECTED]
    assert v == (s/8, s*(1-s)/2)
    assert w == (-s/4, -s+3*s*s/4)
    assert k == k_again == (0, -s*s/32)
    assert determinant(c, v) == s*s*(4-7*s)/64 > 0
    assert determinant(c, w) == s*s*(3*s-4)/32 < 0
    assert determinant(c, k) < 0 and determinant(k, w) < 0

    samples = {}
    for bandwidth, expected_rank in ((Q(1, 10000), 1), (Q(1, 5000), 2), (Q(1, 800), 2), (CAP, 2)):
        columns = {m: [ball(value)*arb(powers[m]).log() if m in powers else arb(0)
                       for value in c] for m in channels}
        for (m, u, v, n), gap in gaps.items():
            strength = (arb(m)/n).sqrt()*arb(powers[n]).log()*spline(gap, ball(bandwidth))
            for row in range(2):
                columns[m][row] += strength*ball(coefficients[u, v][row])
        minors = {f"{m},{n}": determinant(columns[m], columns[n])
                  for m, n in combinations(channels, 2)}
        assert all(x > 0 for x in columns[16])
        if expected_rank == 1:
            assert ball(bandwidth) < gaps[EXPECTED[0]]
            assert all(x.contains(0) for x in minors.values())
        elif ball(bandwidth) < gaps[EXPECTED[1]]:
            assert minors["16,17"] > 0
        else:
            assert minors["16,18"] < 0
        samples[str(bandwidth)] = {
            "rank": expected_rank,
            "columns_1e12": {m: [bounds(x, SCALE) for x in col] for m, col in columns.items()},
            "minors_1e12": {pair: bounds(x, SCALE) for pair, x in minors.items()},
        }

    contacts = []
    for m, u, v, n in EXPECTED:
        lo, hi = exact[m, u, v, n]
        contacts.append({
            "column": m, "mode": [u, v], "prime_power": n, "prime_base": powers[n],
            "signed_center_1e12": bounds(centers[m, u, v], SCALE),
            "gap_exact_enclosure_1e12": [floor(lo*SCALE), ceil(hi*SCALE)],
            "gap_arb_enclosure_1e12": bounds(gaps[m, u, v, n], SCALE),
            "coefficient": list(map(str, coefficients[u, v])),
        })

    print(json.dumps({
        "source_commit": PIN,
        "source_digests": DIGESTS,
        "bandwidth_cap": str(CAP),
        "prime_powers_searched_inclusive": LIMIT,
        "prime_power_count": len(powers),
        "signed_packet_atom_pairs": len(channels)*len(coefficients)*2*len(powers),
        "center_abs_min_max_1e12": [
            bounds(min(map(abs, centers.values())), SCALE)[0],
            bounds(max(map(abs, centers.values())), SCALE)[1],
        ],
        "negative_modes": negative,
        "haar": list(map(str, c)),
        "contacts_in_order": contacts,
        "rank_one_through_first_contact_inclusive": True,
        "rank_two_above_first_contact_through_cap_inclusive": True,
        "samples": samples,
    }, indent=2))


if __name__ == "__main__":
    main()
