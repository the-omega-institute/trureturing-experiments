"""Certify qubit tomography from three conditional Robin candidate frequencies.

Run with python-flint 0.9.0. Each setting erases a single frame from a
three-frame direction address. Test existence of a small Robin ray margin or of
a completion meeting the large-gcd criterion.
"""

from functools import cache
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, ctx


geometry = run_path(str(Path(__file__).with_name("first-frame-qubit-minimum.py")))
ROOT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


@cache
def vertices(address):
    """Follow the base-four branches after the sentinel."""
    if address == 1:
        return ROOT
    parent, digit = divmod(address, 4)
    return geometry["children"](vertices(parent))[digit]


def recode(address, *, from_blueprint):
    """Translate the address, carrying the cyclic vertex order across frame boundaries."""
    digits = []
    while address > 1:
        address, digit = divmod(address, 4)
        digits.append(digit)
    result, offset = 1, 0
    for digit in reversed(digits):
        if from_blueprint:
            if digit == 0:
                converted = 3
            else:
                converted = (offset + digit - 1) % 3
                offset = converted
        elif digit == 3:
            converted = 0
        else:
            converted = 1 + (digit - offset) % 3
            offset = digit
        result = 4 * result + converted
    return result


def event_row(addresses, place, blueprint):
    """Sum the area and vector area of the cells projecting to passing records."""
    step = 64**place
    coarse_bases = {q - (q // step % 64) * step for q in addresses}
    assert len(coarse_bases) == len(addresses)
    if place == 0:
        # All 64 siblings belong to the event, so integrate their common parent.
        cells = (base // 64 for base in sorted(coarse_bases))
    else:
        cells = (base + digit * step for base in sorted(coarse_bases) for digit in range(64))
    row = [arb(0) for _ in range(4)]
    for cell in cells:
        ordered = recode(cell, from_blueprint=True) if blueprint else cell
        area, moment = geometry["effect"](vertices(ordered))
        for j, component in enumerate((area, *moment)):
            row[j] += component
    return row


def ray_addresses(start):
    """Find every ray whose margin ever falls below 17/100."""
    sigma = [0] * (2 * start)
    for divisor in range(1, 2 * start):
        for multiple in range(divisor, 2 * start, divisor):
            sigma[multiple] += divisor

    constant = arb.const_euler().exp()
    cutoff = arb(177) / 1000
    # Every extension with k >= 1 stays above the cutoff.
    assert all(2 * sigma[odd] * 585 <= 2816 * odd for odd in range(1, 2 * start, 2))
    assert constant * arb(64 * start).log().log() - arb(2816) / 585 > cutoff
    assert constant * arb(start).log().log() > arb(449) / 100
    low_margins = {}
    for q in range(start, 2 * start):
        if 1000 * sigma[q] <= (4490 - 177) * q:
            continue
        margin = constant * arb(q).log().log() - arb(sigma[q]) / q
        if margin < cutoff:
            low_margins[q] = margin
        else:
            assert margin > cutoff
    assert low_margins.keys() == {332640, 360360, 277200}
    first, second, third = (low_margins[q] for q in (332640, 360360, 277200))
    assert arb("0.16521") < first < arb("0.16522") < arb(17) / 100
    assert arb(17) / 100 < arb("0.17639") < second < arb("0.17640") < third
    print("two lowest margins", first, second)
    return [332640]


def certify_readout(addresses, determinant_lo, determinant_hi, blueprint=False):
    area, moment = geometry["effect"](ROOT)
    rows = [event_row(addresses, place, blueprint) for place in (2, 1, 0)]
    matrix = arb_mat([[row[j + 1] / area - row[0] * moment[j] / area**2
                       for j in range(3)] for row in rows])
    for setting, row in zip(("first", "middle", "last"), rows):
        print(f"erased {setting}: area and vector area", *row)
    print("mixed-state probabilities", *(row[0] / area for row in rows))
    determinant = matrix.det()
    assert arb(determinant_lo) < determinant < arb(determinant_hi)
    print("centered determinant", determinant)
    inverse = matrix.inv()
    frobenius = sum(value**2 for value in inverse.entries()).sqrt()
    lipschitz = (1 + arb(3).sqrt() / 2)**2 * frobenius
    print("upper bound on the reconstruction Lipschitz constant", lipschitz)


if __name__ == "__main__":
    ctx.prec = 144
    start = 64**3
    print("Robin ray margin below 17/100")
    certify_readout(ray_addresses(start), "-2.514e-16", "-2.513e-16")
    print("same ray with a frame erased in the Octarcon blueprint")
    blueprint = recode(332640, from_blueprint=False)
    assert blueprint == ((64 + 46) * 64 + 50) * 64 + 41
    assert recode(64 * blueprint + 21, from_blueprint=True) == 64 * 332640
    assert recode(64 * blueprint, from_blueprint=True) == 64 * 332640 + 63
    certify_readout([blueprint], "-1.173e-16", "-1.172e-16", blueprint=True)
    # A prefix ending at corner 0, 1 or 2 represents each possible incoming offset.
    for offset in range(3):
        prefix = recode(4 + offset, from_blueprint=False)
        zero_gates = [gate for gate in range(64)
                      if recode(64 * prefix + gate, from_blueprint=True) % 64 == 0]
        assert zero_gates == [(21, 53, 37)[offset]]
    print("large common divisor")
    modulus = 3 * 5 * 7 * 11 * 13 * 17
    passing = [q for q in range(start, 2 * start) if 63 * (modulus // gcd(q, modulus))**2 < modulus]
    assert len(passing) == 217
    certify_readout(passing, "2.6492e-11", "2.6493e-11")
