"""Correct a substitution in a 512-frame Robin divisibility candidate.

Run without arguments for the calibration. Supply a JSON file of 512 ordered
digits (oldest first) to check a received record. Use --verify-minimum to
enumerate the divisors and check the minimal signed-syndrome modulus.
Use --verify-amplitudes to certify separation of unequal signed digit changes
at arbitrary frame positions using ten fixed primes.
Use --two-gate to decode up to two adjacent corrupted gates with the least
allowed modulus. Add --verify-minimum to check all smaller divisors.
Use --verify-burst to certify the 34-bit modulus for all positions and signed changes.
"""

import argparse
import json
from math import lcm
from pathlib import Path


FRAMES = 512
RADIX = 64
MODULUS = 19 * 131 * 149
BURST_MODULUS = 97 * 101 * 103 * 107 * 109
MIN_BURST_MODULUS = 3**4 * 11 * 67 * 101 * 149
_lcm = lcm(*range(1, 217))
ODD_LCM = _lcm // (_lcm & -_lcm)


def remainder(digits, modulus):
    value = 1
    for digit in digits:
        value = (RADIX * value + digit) % modulus
    return value


def correct(digits, width=1):
    """Return the unique possible original under the chosen error-span promise."""
    if not isinstance(digits, (list, tuple)) or len(digits) != FRAMES:
        raise ValueError("expected 512 ordered gate digits")
    if any(type(digit) is not int or not 0 <= digit < RADIX for digit in digits):
        raise ValueError("each gate must be an integer from 0 to 63")

    if width not in (1, 2):
        raise ValueError("the error span must be one or two gates")
    modulus = MODULUS if width == 1 else MIN_BURST_MODULUS
    syndrome = remainder(digits, modulus)
    status = ("no candidate within one substitution" if width == 1
              else "no candidate within two adjacent gates")
    result = {"syndrome": syndrome, "status": status}
    if syndrome == 0:
        if remainder(digits, ODD_LCM) == 0:
            result["status"] = "received record passes divisibility"
        return result

    step = pow(RADIX, -1, modulus)
    residue = syndrome
    for index in range(FRAMES - 1, -1, -1):
        delta = residue if residue <= modulus // 2 else residue - modulus
        if abs(delta) < RADIX**width and delta % RADIX:
            first = max(0, index + 1 - width)
            received = digits[first:index + 1]
            original = 0
            for digit in received:
                original = RADIX * original + digit
            original -= delta
            if 0 <= original < RADIX**len(received):
                candidate = list(digits)
                for slot in range(index, first - 1, -1):
                    original, candidate[slot] = divmod(original, RADIX)
                if remainder(candidate, ODD_LCM) == 0:
                    result.update(status="one possible correction", index=first,
                                  received=received, original=candidate[first:index + 1])
                    if width == 1:
                        result.update(received=received[0], original=candidate[index])
            return result
        residue = residue * step % modulus
    return result


def separates_errors(modulus):
    """Compare two positions after cancelling their common power of 64."""
    power = 1
    for _ in range(1, FRAMES):
        power = RADIX * power % modulus
        for magnitude in range(1, RADIX):
            residue = magnitude * power % modulus
            if min(residue, modulus - residue) < RADIX:
                return False
    return True


def verify_minimum():
    count = 1 + 2 * (RADIX - 1) * FRAMES
    rejected = 0
    for modulus in range(count, MODULUS, 2):
        if ODD_LCM % modulus == 0:
            if separates_errors(modulus):
                raise ArithmeticError(f"smaller separating divisor: {modulus}")
            rejected += 1

    errors = {0}
    power = 1
    for _ in range(FRAMES):
        errors.update(delta * power % MODULUS for delta in range(1 - RADIX, RADIX))
        power = RADIX * power % MODULUS
    if ODD_LCM % MODULUS or len(errors) != count:
        raise ArithmeticError("the reported check modulus does not separate the errors")
    return {"minimum_modulus": MODULUS, "distinct_syndromes": len(errors),
            "smaller_divisors_checked_above_counting_bound": rejected}


def calibration():
    lower = RADIX**FRAMES
    address = lower + (-lower) % ODD_LCM
    if address % 2 == 0:
        address += ODD_LCM
    digits = [(address >> (6 * j)) & 63 for j in reversed(range(FRAMES))]
    index = FRAMES - 1 - 211
    digits[index] = 37
    return digits


def burst_calibration():
    # Force the last 103 gates of the original to zero. The new two digits
    # then replace actual zeros within the record without propagating a carry.
    multiple = ODD_LCM * RADIX**103
    lower = RADIX**FRAMES
    original = lower + (-lower) % multiple
    received = original + 3007 * RADIX**101
    if received >= 2 * lower:
        raise ArithmeticError("calibration exceeds the sentinel interval")
    return [(received >> (6 * j)) & 63 for j in reversed(range(FRAMES))]


def verify_burst(modulus=BURST_MODULUS):
    """Cancel the common shift and test every possible remaining position gap."""
    limit = RADIX**2 - 1
    amplitudes = [a for a in range(1, limit + 1) if a % RADIX]
    if modulus <= 2 * limit or ODD_LCM % modulus:
        raise ArithmeticError("invalid modulus for the two-gate window")
    for gap in range(1, FRAMES):
        factor = pow(RADIX, gap, modulus)
        for amplitude in amplitudes:
            residue = amplitude * factor % modulus
            magnitude = min(residue, modulus - residue)
            if magnitude <= limit and magnitude % RADIX:
                raise ArithmeticError(f"collision at gap {gap}, amplitude {amplitude}")
    return {"modulus": modulus, "bits": modulus.bit_length(),
            "distinct_syndromes_with_left_overhang": 1 + 2 * len(amplitudes) * FRAMES,
            "distinct_syndromes_within_record": (1 + 2 * len(amplitudes) * (FRAMES - 1)
                                                + 2 * (RADIX - 1))}


def small_odd_divisors(bound):
    divisors = [1]
    remaining = ODD_LCM
    for prime in range(3, 217, 2):
        if remaining % prime:
            continue
        additions = []
        power = 1
        while remaining % prime == 0:
            remaining //= prime
            power *= prime
            limit = bound // power
            additions.extend(n * power for n in divisors if n <= limit)
        divisors.extend(additions)
    return divisors


def find_burst_collision(modulus):
    """Use the Euclidean algorithm to propose concrete in-record collisions."""
    power = 1
    for gap in range(1, FRAMES):
        power = RADIX * power % modulus
        limit = RADIX - 1 if gap == FRAMES - 1 else RADIX**2 - 1
        old_r, r = modulus, power
        old_a, a = 0, 1
        while r and a <= limit:
            if r < RADIX**2 and r % RADIX and a % RADIX:
                # Consecutive remainders have alternating signs modulo modulus.
                actual = a * power % modulus
                if actual in (r, modulus - r):
                    return True
            quotient, remainder = divmod(old_r, r)
            old_r, r = r, remainder
            old_a, a = a, old_a + quotient * a
    return False


def verify_burst_minimum():
    certificate = verify_burst(MIN_BURST_MODULUS)
    # Below 64**4, write N = A * 64**2 + B. The two legal two-digit
    # changes A * 64**2 and -B already collide, allowing A = 0 (no error).
    rejected = 0
    for modulus in small_odd_divisors(MIN_BURST_MODULUS - 1):
        if modulus >= RADIX**4:
            if not find_burst_collision(modulus):
                raise ArithmeticError(f"missing in-record collision for {modulus}")
            rejected += 1
    return {**certificate, "smaller_divisors_checked_above_four_digit_bound": rejected}


def verify_amplitudes():
    """Matching syndromes would make b/a a sixth power since 64 = 2**6."""
    # Simultaneously negating the two signed changes lets us take a positive.
    pairs = {(a, b) for a in range(1, RADIX) for b in range(1 - RADIX, RADIX)
             if b != 0 and b != a}
    total = len(pairs)
    counts = {}
    for prime in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        powers = {pow(value, 6, prime) for value in range(1, prime)}
        separated = {(a, b) for a, b in pairs if a % prime and b % prime
                     and b * pow(a, -1, prime) % prime not in powers}
        counts[prime] = len(separated)
        pairs -= separated
    if pairs:
        raise ArithmeticError(f"no separating prime for {min(pairs)}")
    return {"signed_pairs_up_to_common_sign": total, "first_separated_by": counts}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", nargs="?", type=Path, help="JSON array in writing order")
    parser.add_argument("--verify-minimum", action="store_true")
    parser.add_argument("--verify-amplitudes", action="store_true")
    parser.add_argument("--two-gate", action="store_true")
    parser.add_argument("--verify-burst", action="store_true")
    args = parser.parse_args()
    try:
        if args.record:
            digits = json.loads(args.record.read_text())
        else:
            digits = burst_calibration() if args.two_gate else calibration()
        result = correct(digits, width=2 if args.two_gate else 1)
        if args.verify_minimum:
            result["verification"] = verify_burst_minimum() if args.two_gate else verify_minimum()
        if args.verify_amplitudes:
            result["amplitude_certificate"] = verify_amplitudes()
        if args.verify_burst:
            result["burst_certificate"] = verify_burst()
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
