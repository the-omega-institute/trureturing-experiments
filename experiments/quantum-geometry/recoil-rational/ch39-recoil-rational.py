"""Exact cyclic recoil phase residues and an attaining momentum label."""

from math import gcd


def nearest_residue(numerator, denominator):
    offset = (numerator - denominator) % 2
    residue = denominator - offset
    if denominator == 1:
        label = 0
    else:
        inverse = pow(numerator, -1, denominator)
        label = inverse * ((residue - numerator) // 2)
    assert (numerator * (2 * label + 1) - residue) % (2 * denominator) == 0
    return offset, label


def check(numerator, denominator):
    orbit = {
        numerator * (2 * label + 1) % (2 * denominator)
        for label in range(denominator)
    }
    assert orbit == set(range(numerator % 2, 2 * denominator, 2))
    offset, label = nearest_residue(numerator, denominator)
    assert min(abs(value - denominator) for value in orbit) == offset
    return offset, label


def main():
    assert check(0, 1)[0] == 1
    assert check(1, 1)[0] == 0
    assert check(1, 2)[0] == 1
    assert check(2, 3)[0] == 1
    assert check(3, 5)[0] == 0
    assert check(-1, 2)[0] == 1
    fixtures = 0
    for denominator in range(1, 38):
        for numerator in range(-40, 41):
            if gcd(numerator, denominator) == 1:
                check(numerator, denominator)
                fixtures += 1
    print(f"Exact parity and nearest-residue attainment verified for {fixtures} coprime pairs.")


if __name__ == "__main__":
    main()
