"""Correct a single substituted gate of a 512-frame Robin divisibility candidate.

Run without arguments for the calibration. Supply a JSON file of 512 ordered
digits (oldest first) to check a received record. Use --verify-minimum to
enumerate the divisors and check the minimal signed-syndrome modulus.
"""

import argparse
import json
from math import lcm
from pathlib import Path


FRAMES = 512
RADIX = 64
MODULUS = 19 * 131 * 149
_lcm = lcm(*range(1, 217))
ODD_LCM = _lcm // (_lcm & -_lcm)


def remainder(digits, modulus):
    value = 1
    for digit in digits:
        value = (RADIX * value + digit) % modulus
    return value


def correct(digits):
    """Return the unique possible original under the one-substitution promise."""
    if not isinstance(digits, (list, tuple)) or len(digits) != FRAMES:
        raise ValueError("expected 512 ordered gate digits")
    if any(type(digit) is not int or not 0 <= digit < RADIX for digit in digits):
        raise ValueError("each gate must be an integer from 0 to 63")

    syndrome = remainder(digits, MODULUS)
    result = {"syndrome": syndrome, "status": "no candidate within one substitution"}
    if syndrome == 0:
        if remainder(digits, ODD_LCM) == 0:
            result["status"] = "received record passes divisibility"
        return result

    step = pow(RADIX, -1, MODULUS)
    residue = syndrome
    for index in range(FRAMES - 1, -1, -1):
        delta = residue if residue <= MODULUS // 2 else residue - MODULUS
        if abs(delta) < RADIX:
            original = digits[index] - delta
            if 0 <= original < RADIX:
                candidate = list(digits)
                candidate[index] = original
                if remainder(candidate, ODD_LCM) == 0:
                    result.update(status="one possible correction", index=index,
                                  received=digits[index], original=original)
            return result
        residue = residue * step % MODULUS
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", nargs="?", type=Path, help="JSON array in writing order")
    parser.add_argument("--verify-minimum", action="store_true")
    args = parser.parse_args()
    try:
        digits = json.loads(args.record.read_text()) if args.record else calibration()
        result = correct(digits)
        if args.verify_minimum:
            result["verification"] = verify_minimum()
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
