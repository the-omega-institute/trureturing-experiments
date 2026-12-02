"""Certify the two-prime mass/CP inverse and its finite Wilson-angle screen."""

import argparse
from fractions import Fraction
import json
from math import gcd, lcm
from pathlib import Path

from flint import acb, arb, ctx


RHO = Fraction(1, 2500)
J = Fraction(3, 100_000)
ANGLE_NANOTURNS = ("6.8990", "6.8995")
HEIGHT_LIMIT = 10**10
WORD = 2**64
ROOT_DENOMINATOR = 10**24


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def real(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def integer(value):
    result = value.unique_fmpz()
    require(result is not None, "integer rounding is ambiguous")
    return int(result)


def outward_ticks(value, scale):
    scaled = value * scale
    return [integer(scaled.lower().floor()) - 1, integer(scaled.upper().ceil()) + 1]


def polynomial(h):
    t = 144 * h**2 * J**2
    coefficients = [9*h**2 - 1 - 8*t, 9*h**2 - 5 - 12*t, -8 - 6*t, -4 - t]
    denominator = lcm(*(term.denominator for term in coefficients))
    integers = [int(term * denominator) for term in coefficients]
    divisor = gcd(*integers)
    return [term // divisor for term in integers]


def evaluate(coefficients, x):
    total = 0
    for coefficient in reversed(coefficients):
        total = total*x + coefficient
    return total


def isolate(coefficients):
    intervals = ((-2, Fraction(-3, 2)), (-1, Fraction(-3, 4)), (Fraction(1, 2), 1))
    ticks = []
    for left, right in intervals:
        left = Fraction(left)
        right = Fraction(right)
        sign = evaluate(coefficients, left) > 0
        require(evaluate(coefficients, left) * evaluate(coefficients, right) < 0,
                "isolation interval must change sign")
        while right - left > Fraction(1, 4*ROOT_DENOMINATOR):
            middle = (left + right) / 2
            value = evaluate(coefficients, middle)
            require(value != 0, "unexpected rational midpoint root")
            if (value > 0) == sign:
                left = middle
            else:
                right = middle
        low = (left * ROOT_DENOMINATOR).__floor__()
        high = (right * ROOT_DENOMINATOR).__ceil__()
        require(evaluate(coefficients, Fraction(low, ROOT_DENOMINATOR))
                * evaluate(coefficients, Fraction(high, ROOT_DENOMINATOR)) < 0,
                "rounded rational interval must change sign")
        ticks.append([low, high])
    require(all(a[1] < b[0] for a, b in zip(ticks, ticks[1:])), "distinct root boxes")
    require(len(ticks) == len(coefficients) - 1, "degree bound exhausts all roots")
    return ticks


def energy_loss(u, angle):
    coupling = real("5e-8")
    sources = 21
    x = 2 * (arb.pi() * angle).sin() / coupling
    return coupling**2 * -(-sources*x*u).expm1() / (19*sources)


def reconstruct(c, h, angle_left, angle_right):
    overlap = (1 + 2*c) / 3
    require(-1 < c and c < 1 and abs(overlap) < h, "strict CP/positivity domain")
    imbalance_square = (h**2 - overlap**2) / (1 - overlap**2)
    require(0 < imbalance_square and imbalance_square < 1, "positive distinct weights")
    imbalance = imbalance_square.sqrt()
    # Sum of weights is one. The labels a and b carry the sign of CP.
    small, large = (1 - imbalance)/2, (1 + imbalance)/2
    abs_sine = (1 - c**2).sqrt()
    phase = c.acos() / (2 * arb.pi())
    require(0 < phase and phase < arb(1)/2, "principal phase inside the half circle")
    for a, b, sine in ((small, large, abs_sine), (large, small, -abs_sine)):
        z = acb(c, sine)
        delta = ((a-b)**2 + 4*a*b*overlap**2).sqrt()
        minor, major = (1 - delta)/2, (1 + delta)/2
        loop = (a + b*z.conjugate())**2 * (a + b*z**2) / 27
        signed_j = loop.imag / (minor * major * delta)
        require((minor / major).contains(real(RHO)) and signed_j.contains(real(J))
                and signed_j > 0, "direct Gram spectrum and signed complex loop")
    loss = 1 - ((1 + c) / 2).sqrt()
    return {
        "a_over_sum_when_im_z_positive_ticks_1e18": outward_ticks(small, 10**18),
        "b_over_sum_when_im_z_positive_ticks_1e18": outward_ticks(large, 10**18),
        "absolute_phase_turns_ticks_1e21": outward_ticks(phase, 10**21),
        "min_loss_ticks_1e18": outward_ticks(loss, 10**18),
        "energy_bound_endpoints_ticks_1e33": [
            outward_ticks(energy_loss(loss, angle), 10**33)
            for angle in (angle_left, angle_right)
        ],
    }, phase


def floor_sum(count, modulus, rate, offset):
    """Sum floor((rate*k + offset)/modulus) for 0 <= k < count."""
    total = 0
    while True:
        quot_rate, rate = divmod(rate, modulus)
        quot_offset, offset = divmod(offset, modulus)
        total += count * (count - 1) // 2 * quot_rate + count * quot_offset
        height = rate * count + offset
        if height < modulus:
            return total
        # Count lattice points below the old numerator by horizontal rows.
        count, offset = divmod(height, modulus)
        modulus, rate = rate, modulus


def nearest_word(value):
    scaled = WORD * value
    nearest = integer((scaled + arb(1)/2).floor())
    require(abs(scaled - nearest) < arb(1)/2, "nearest word is unique")
    return nearest % WORD


def circle_count(count, rate, offset, radius):
    require(0 <= radius < WORD//2, "phase radius is smaller than half a circle")
    # Add the counts in [0,radius] and [WORD-radius,WORD-1].
    return count + floor_sum(count, WORD, rate, offset + radius) - floor_sum(
        count, WORD, rate, offset + WORD - radius - 1
    )


def screen(phases, angle_left, angle_right):
    chord = [(1 - arb(j)/1734).acos() for j in (724, 804)]
    delta = chord[1] - chord[0]
    speed = delta / (2 * arb.pi())
    rate = arb("1.5").log() / delta
    k_max = integer((HEIGHT_LIMIT * speed + angle_right).floor())
    require(0 < speed and 0 < rate and 0 < k_max < WORD, "positive beat and valid prefix")
    center = (angle_left + angle_right) / 2
    angular_radius = (angle_right - angle_left) / 2
    rounded_rate = nearest_word(rate)
    rows = []
    for root_number, phase in enumerate(phases, start=1):
        phase_center = phase.mid()
        error = rate * angular_radius + phase.rad() + real(Fraction(k_max + 1, 2*WORD))
        radius = integer((WORD * error).upper().ceil())
        require(arb(radius) / WORD >= error, "outward word radius")
        for sign_d in (-1, 1):
            for sign_phase in (-1, 1):
                offset = nearest_word(-sign_d * rate * center - sign_phase * phase_center)
                count = circle_count(k_max + 1, rounded_rate, offset, radius)
                require(count == 0, "phase/angle gate retained a winding")
                rows.append([root_number, sign_d, sign_phase, offset, radius, count])
    return {
        "height_limit": HEIGHT_LIMIT,
        "windings_inclusive": [0, k_max],
        "phase_convention": "gamma*log(3/2)/(2*pi) modulo 1",
        "word_modulus": WORD,
        "rate_word": rounded_rate,
        "row_fields": ["physical_root", "sign_angle", "sign_phase", "offset", "radius", "count"],
        "rows": rows,
    }


def certificate():
    ctx.prec = 192
    ctx.threads = 1
    h = (1 - RHO)/(1 + RHO)
    coefficients = polynomial(h)
    ticks = isolate(coefficients)
    angle_left, angle_right = [real(value) / 10**9 for value in ANGLE_NANOTURNS]
    require(0 < angle_left and angle_left < angle_right and angle_right < arb(1)/2,
            "angle box lies in the monotone sine interval")
    cap = (3*h - 1)/2
    require(Fraction(ticks[0][1], ROOT_DENOMINATOR) < -1
            and all(Fraction(-1) < Fraction(low, ROOT_DENOMINATOR)
                    < Fraction(high, ROOT_DENOMINATOR) < cap for low, high in ticks[1:]),
            "first root is outside the circle and the others are admissible")
    reconstructions, phases = [], []
    for lower, upper in ticks[1:]:
        c = real(Fraction(lower, ROOT_DENOMINATOR)).union(real(Fraction(upper, ROOT_DENOMINATOR)))
        result, phase = reconstruct(c, real(h), angle_left, angle_right)
        reconstructions.append(result)
        phases.append(phase)
    mass_loss = 1 - real((2 - RHO) / (2*(1 + RHO))).sqrt()
    irreducibility_prime = 13
    residues = [evaluate(coefficients, c) % irreducibility_prime for c in range(irreducibility_prime)]
    require(coefficients[-1] % irreducibility_prime != 0 and all(residues),
            "degree-three reduction has no root")
    return {
        "rho": str(RHO),
        "signed_J": str(J),
        "h": str(h),
        "physical_cosine_upper": str(cap),
        "arb_bits": ctx.prec,
        "polynomial_ascending": coefficients,
        "irreducibility_prime": irreducibility_prime,
        "polynomial_values_mod_prime": residues,
        "root_denominator": ROOT_DENOMINATOR,
        "all_roots": ticks,
        "physical_root_rows": [1, 2],
        "positive_imaginary_reconstructions": reconstructions,
        "angle_abs_nanoturns": ANGLE_NANOTURNS,
        "mass_only_energy_bound_left_ticks_1e33": outward_ticks(energy_loss(mass_loss, angle_left), 10**33),
        "same_height_screen": screen(phases, angle_left, angle_right),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path, help="compare to the published JSON certificate")
    args = parser.parse_args()
    result = json.dumps(certificate(), ensure_ascii=False, indent=2) + "\n"
    if args.compare:
        require(json.loads(result) == json.loads(args.compare.read_text(encoding="utf-8")),
                "published certificate differs from recomputation")
    print(result, end="")


if __name__ == "__main__":
    main()
