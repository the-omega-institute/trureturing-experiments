"""Replay the fixed-height prime-weighted readout of ten native Wilson plaquettes."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import ceil, floor
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx, fmpq

HERE = Path(__file__).resolve().parent
CUTOFF = 1024
CHANNELS = {16: 2, 17: 17, 18: None}
SHAPE = Fraction(3822025, 12563572)
FREQUENCY_CERT = "ch39-integer-wilson-prime-bands.py"
FREQUENCY_SHA = "4339a70bf667fc38eca20bacc4a81aea019161fd7ed4a63798410070c6b63708"
HEIGHT_CERT = "ch39-prime-two-zero-heights.u96be"
HEIGHT_SHA = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"


def certified_bytes(name, digest):
    data = (HERE / name).read_bytes()
    assert sha256(data).hexdigest() == digest, name
    return data


def ball(value):
    return arb(fmpq(value.numerator, value.denominator))


def grid_bounds(value, scale):
    value *= scale
    return [int(value.lower().floor().unique_fmpz()), int(value.upper().ceil().unique_fmpz())]


def complex_bounds(value):
    return [grid_bounds(value.real, 10**8), grid_bounds(value.imag, 10**8)]


def fourier(harmonic):
    coefficients = {}
    for i, j in product(range(-2, 3), repeat=2):
        u, v = harmonic(1, i), harmonic(1, j)
        uu, vv = harmonic(2, i), harmonic(2, j)
        coefficients[i, j] = (
            8 * SHAPE * u * v + 16 * SHAPE * (uu * v + u * vv) - 32 * SHAPE**2 * uu * vv
        )
    assert all(coefficients.values())
    assert coefficients[0, 0] == 8 * SHAPE - Fraction(9, 2) * SHAPE**2
    assert all(c == coefficients[-i, -j] for (i, j), c in coefficients.items())
    return coefficients


def check_frequencies(certificate, coefficients, a, b):
    plus, times, absolute = (certificate[key] for key in ("plus", "times", "absolute"))
    arcs = [certificate["arc"](d) for d in (244, 724, 804)]
    alpha, beta = (plus(arc, times(-1, arcs[0])) for arc in arcs[1:])
    for interval, real in zip((alpha, beta), (a, b), strict=True):
        assert ball(interval[0]) < real < ball(interval[1])
    log_unit = certificate["log_unit"]
    log_two = log_unit(Fraction(2))

    def logn(n):
        k = n.bit_length() - 1
        return plus(times(k, log_two), log_unit(Fraction(n, 1 << k)))

    atoms = {n: logn(n) for n in range(2, 1025) if certificate["prime_power"](n)}
    assert 1024 in atoms
    summary = {}
    for m, prime in CHANNELS.items():
        assert (m in atoms) == (prime is not None)
        if prime is not None:
            assert next(d for d in range(2, m + 1) if m % d == 0) == prime
        negative_modes = []
        shifted_gaps = []
        for i, j in coefficients:
            signed = plus(logn(m), plus(times(2*i, alpha), times(2*j, beta)))
            assert signed[0] > 0 or signed[1] < 0
            if signed[1] < 0:
                negative_modes.append((2*i, 2*j))
            if (i, j) == (0, 0):
                continue
            folded = absolute(signed)
            assert folded[1] < atoms[1024][0]
            shifted_gaps.extend(
                (absolute(plus(folded, times(-1, logp))), (2*i, 2*j), n)
                for n, logp in atoms.items()
            )
        shifted_gaps.sort()
        interval, mode, atom = shifted_gaps[0]
        assert 0 < interval[0] <= interval[1] < shifted_gaps[1][0][0]
        assert negative_modes == [(-4, -4)]
        summary[m] = {
            "positive": len(coefficients) - len(negative_modes), "negative_modes": negative_modes,
            "nearest_shifted_mode": mode, "nearest_prime_power": atom,
            "log_gap_1e8": [floor(interval[0] * 10**8), ceil(interval[1] * 10**8)],
        }
    upper_gap = Fraction(summary[17]["log_gap_1e8"][1], 10**8)
    assert 1 - (CUTOFF * upper_gap)**2 / 24 > Fraction(99928, 100000)
    return summary


def height_balls():
    data = certified_bytes(HEIGHT_CERT, HEIGHT_SHA)
    assert len(data) == 72152 * 12
    cut_count = arb(CUTOFF).zeta_nzeros()
    assert cut_count.is_exact() and cut_count.unique_fmpz() == 668
    count = int(cut_count.unique_fmpz())
    guards = acb.zeta_zeros(1, count + 1)
    heights = []
    for index, zero in enumerate(guards):
        assert zero.real == arb(1) / 2
        code = int.from_bytes(data[12*index:12*(index + 1)], "big")
        height = (arb(code) + arb(0, arb(1) / 2)) / 2**80
        assert height.contains(zero.imag)
        heights.append(height)
    assert heights[0] > 0
    assert all(left < right for left, right in zip(heights[:-1], heights[1:], strict=True))
    assert heights[-2] < CUTOFF < heights[-1]
    return heights[:-1]


def multiply(q, r):
    a, b, c, d = q
    w, x, y, z = r
    return (
        a*w - b*x - c*y - d*z, a*x + b*w + c*z - d*y,
        a*y - b*z + c*w + d*x, a*z + b*y - c*x + d*w,
    )


def inverse(q):
    return (q[0], *(-v for v in q[1:]))


def commutator(q, r):
    return multiply(multiply(multiply(q, r), inverse(q)), inverse(r))


def wilson_trace(p1, p2, shape):
    su, cu = p1.sin_cos()
    sv, cv = p2.sin_cos()
    u = cu, su, arb(0), arb(0)
    v = cv, sv * (1 - shape).sqrt(), sv * shape.sqrt(), arb(0)
    links = u, v, inverse(u), inverse(v), inverse(commutator(u, v))
    return sum(1 - commutator(q, r)[0] for q, r in combinations(links, 2))


def readouts(heights, coefficients, a, b):
    shape = ball(SHAPE)
    p0 = ball(coefficients[0, 0])
    readings = []
    for height in heights:
        x, y = (height*a).sin()**2, (height*b).sin()**2
        area = shape * x * y
        readings.append(8 * area * (1 + 2*(x + y) - 4*area))
    for index in (0, 34, len(heights) - 1):
        t = heights[index]
        assert wilson_trace(a*t, b*t, shape).overlaps(readings[index])

    rows = {}
    for m, prime in CHANNELS.items():
        logm = arb(m).log()
        scale = -2 * arb.pi() * arb(m).sqrt() / CUTOFF
        measured = scale * sum(
            acb(0, logm*t).exp() * value for t, value in zip(heights, readings, strict=True)
        )
        modes = {}
        for (i, j), coefficient in coefficients.items():
            frequency = logm + 2*i*a + 2*j*b
            assert frequency > 0 or frequency < 0
            character = sum(acb(0, abs(frequency)*t).exp() for t in heights)
            if frequency < 0:
                character = character.conjugate()
            modes[i, j] = scale * ball(coefficient) * character
        assert measured.overlaps(sum(modes.values()))
        expected = arb(0) if prime is None else p0 * arb(prime).log()
        carrier_error = modes.pop((0, 0)) - expected
        shifted = sum(modes.values())
        error = measured - expected
        assert error.overlaps(carrier_error + shifted)
        rows[m] = {
            "reading_1e8": complex_bounds(measured),
            "main_term_1e8": grid_bounds(expected, 10**8),
            "carrier_error_1e8": complex_bounds(carrier_error),
            "shifted_total_1e8": complex_bounds(shifted),
            "error_1e8": complex_bounds(error),
            "absolute_error_1e8": grid_bounds(abs(error), 10**8),
        }
    return rows


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    ctx.prec = 192
    ctx.threads = 1
    certified_bytes(FREQUENCY_CERT, FREQUENCY_SHA)
    certificate = run_path(str(HERE / FREQUENCY_CERT))
    coefficients = fourier(certificate["harmonics"])
    reference, long_one, long_two = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    a, b = long_one - reference, long_two - reference
    signs = check_frequencies(certificate, coefficients, a, b)
    heights = height_balls()
    print(json.dumps({
        "cutoff": CUTOFF, "zero_count": len(heights), "haar_constant": str(coefficients[0, 0]),
        "frequency_certificate": signs, "readouts": readouts(heights, coefficients, a, b),
    }, indent=2))


if __name__ == "__main__":
    main()
