"""Certify two different minimizing zero-gate depths with identical four prime valuations."""

from fractions import Fraction

from flint import arb, ctx, fmpz


DEPTH = 2860
TAIL_BITS = 256
PRIME_LIMIT = 200000
CASES = (
    (0x204A709008ADBC219140E937C434F63AD0690EE0301118EA88DCD2A34FB45CE6,
     2, "11.8794", "11.9030"),
    (0x373B8F811526B8F58711206A16171193388420D71C0D0AAA9266874F40523578,
     3, "11.5019", "11.5272"),
)


def certify(mask, minimum, lower, upper, primes):
    # Bit j selects corner gate 21 at the j-th place from the right.
    assert mask.bit_count() == 109 and mask.bit_length() <= TAIL_BITS
    n = 64**(DEPTH - TAIL_BITS)
    for j in reversed(range(TAIL_BITS)):
        n = 64 * n + 21 * ((mask >> j) & 1)
    n = 64 * n + 41
    remainder = n
    known = Fraction(1)
    valuations = {}
    for p in primes:
        if remainder % p:
            continue
        power, exponent = 1, 0
        while remainder % p == 0:
            remainder //= p
            power *= p
            exponent += 1
        valuations[p] = exponent
        known *= Fraction(p * power - 1, (p - 1) * power)
    assert {p: valuations[p] for p in (3, 5, 7, 11)} == {3: 13, 5: 8, 7: 7, 11: 6}
    assert n % 2 == 1
    low = arb(known.numerator) / known.denominator
    # Each remaining prime p contributes log D(p^a) < 1/(p-1).
    high = low * (arb(remainder).log() / (PRIME_LIMIT * arb(PRIME_LIMIT).log())).exp()
    c = arb.const_euler().exp()
    refs = [c * arb(n * 64**j).log().log() for j in range(6)]
    inv = [arb(1) / 64**j for j in range(6)]
    for j in range(5):
        if j == minimum:
            continue
        # R(64^j n)-R(64^k n) has a common D(n) in both terms.
        abundance = low if j < minimum else high
        assert refs[j] - refs[minimum] + abundance * (inv[j] - inv[minimum]) > 0
    # For every j >= 5 use the reference at depth five and D(64^j n) < 2D(n).
    assert refs[5] - refs[minimum] - high * inv[minimum] > 0
    factor = 2 - inv[minimum]
    assert arb(lower) < refs[minimum] - factor * high
    assert refs[minimum] - factor * low < arb(upper)
    print(f"{mask:#x}: unique minimum at {minimum}, margin in ({lower}, {upper})")


def main():
    ctx.prec = 180
    primes = [p for p in range(3, PRIME_LIMIT + 1, 2) if fmpz(p).is_prime()]
    for case in CASES:
        certify(*case, primes)


if __name__ == "__main__":
    main()
