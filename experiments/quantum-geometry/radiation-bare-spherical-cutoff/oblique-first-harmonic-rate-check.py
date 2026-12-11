"""Exact finite replay for the R183/R185 candidate, using the landed programs."""

from fractions import Fraction
from hashlib import sha256
from math import ceil, floor, isqrt
from pathlib import Path
import runpy
import subprocess
import sys


REPLAY_DIRECTORY = Path(__file__).resolve().parent

PROGRAMS = (
    (
        "oblique-common-affine-plane-check",
        "f60e2f62ee525f04fe2ec9588ef239414f899cf081fccbd362f476c762cb4a3d",
        "a8bad85d986e75e49fdff6af459326fa17566f46f9d62abc67abed0ca8166ba4",
    ),
    (
        "oblique-low-longitudinal-check",
        "abc454a0b6f215c9d14fd8f5eb71dec2591f76d83f6fcbc37096d4855fa8c520",
        "4ee3f8d2007e4d828b6ab2620395ef4256880f1aea2692615d16f5b55e19375c",
    ),
)


def replay_landed_program(name, script_digest, output_digest):
    source = REPLAY_DIRECTORY / f"{name}.py"
    expected = source.with_suffix(".txt").read_bytes()
    assert sha256(source.read_bytes()).hexdigest() == script_digest
    assert sha256(expected).hexdigest() == output_digest
    result = subprocess.run(
        [sys.executable, "-I", "-B", str(source)],
        cwd=Path(__file__).resolve().parent,
        capture_output=True,
        check=True,
    )
    assert result.stderr == b""
    assert result.stdout == expected
    print(f"{name}: matched landed stdout byte for byte")
    return runpy.run_path(str(source))


def check_caps(disk_moments):
    # N=269 puts nonempty equality shells on both sides of the split.
    cases = (
        Fraction(10), Fraction(16), Fraction(97, 2), Fraction(81, 4),
        Fraction(256), Fraction(257), Fraction(269), Fraction(324),
        Fraction(6561), Fraction(6562),
    )

    def disk_count(cap):
        return disk_moments(cap)[0] if cap >= 0 else 0

    shell_examples = {}
    for radius2 in cases:
        inclusive, strict = floor(radius2), ceil(radius2) - 1
        h_star = isqrt(isqrt(isqrt(strict))) + 1
        assert (h_star - 1)**8 < radius2 <= h_star**8
        limit = isqrt(inclusive)
        shell = {}
        for h in range(1, limit + 1):
            observed = 2 * (disk_count(inclusive - h*h) - disk_count(strict - h*h))
            if radius2.denominator == 1:
                k = inclusive - h*h
                count = 0
                for m in range(-isqrt(k), isqrt(k) + 1):
                    remainder = k - m*m
                    root = isqrt(remainder)
                    if root*root == remainder:
                        count += 1 if root == 0 else 2
                assert observed == 2 * count
            else:
                assert observed == 0
            if observed:
                shell[h] = observed
        shell_examples[radius2] = (h_star, shell)
    assert shell_examples[256][1][16] == 2
    h_star, shell = shell_examples[269]
    assert h_star == 3 and shell[2] == shell[3] == 32
    assert shell_examples[324][1].get(1, 0) == 0
    assert shell_examples[324][1][2] == 16
    assert shell_examples[6561][0] == 3
    assert shell_examples[6562][0] == 4 and shell_examples[6562][1][3] == 16
    for k in (4, 6, 8):
        radius = k*k + 2
        assert 2**4 < radius
        assert 2**2 + (radius - 2)**2 + (2*k)**2 == radius**2
    print(f"sharp caps, axial d(0), and bottom/high split: {len(cases)} squared radii")


def check_cone(disk_moments):
    cap = 40
    outer = isqrt(cap)
    diagonal = isqrt(cap // 2)
    # One octant uses all positive-axis points, excludes the diagonal, and
    # takes one representative of each eight-point orbit off the boundaries.
    expected = (disk_moments(cap)[0] - 1 - 4*outer - 4*diagonal) // 8 + outer
    observed = sum(m*m + k*k <= cap for m in range(1, outer + 1) for k in range(m))
    assert observed == expected
    patch = {(m, k) for m in range(1, outer + 1) for k in range(m) if 9 <= m*m + k*k <= cap}
    assert (3, 0) in patch and (3, 3) not in patch and (2, 1) not in patch
    assert 1 + 3**2 == 10
    assert 1 + 3**2 <= floor(Fraction(10))
    assert 1 + 3**2 > ceil(Fraction(10)) - 1
    assert Fraction(1, 2) * Fraction(1, 8) == Fraction(1, 16)
    print("cone ray and radial endpoints, orbit count, and coefficient ratio 1/16")


def check_rate(arithmetic):
    a = Fraction(4, 9)
    mul, scale, i = (arithmetic[key] for key in ("mul", "scale", "I"))
    # The two slice/preparation minus signs cancel. Multiply i Lambda'/R
    # by exp(-i*pi/2), then account for the two longitudinal signs.
    assert scale(2, mul(scale(-2*a, i), scale(-1, i))) == (Fraction(-16, 9), 0)
    assert mul((Fraction(81, 97), Fraction(36, 97)), (1, -a)) == (1, 0)

    for ell in (Fraction(1, 1024), Fraction(2, 1024), Fraction(3, 2048)):
        nu = 1 - Fraction(3, 2)*ell
        assert 2*nu + 3*ell == 2
        assert Fraction(4, 3)/nu >= Fraction(4, 3)
    for ratio in (Fraction(1, 4), Fraction(1), Fraction(9), Fraction(16)):
        sigma = ratio / (1 + ratio)
        sigma_prime = 2*sigma*(1 - sigma)
        assert sigma**2/4 - sigma_prime/2 == 5*sigma**2/4 - sigma
    rate = Fraction(2, 3)
    assert 9 + 9*rate/(2 - rate) == Fraction(27, 2)
    assert -1 + rate == -Fraction(1, 3)  # right optical integrand exponent
    assert 1 - Fraction(1, 4) - rate == Fraction(1, 12)
    assert 1 - rate == Fraction(1, 3)
    for h in (2, 3, 15, 16, 17, 200):
        frequencies = (h - 1, -h - 1)
        assert all(frequency != 0 for frequency in frequencies)
        assert all(Fraction(h, abs(frequency)) <= 2 for frequency in frequencies)
    assert (1 - 1, -1 - 1) == (0, -2)
    # |(p^-2)'| >= 1/4 on [1,2].  Divide the endpoint separation
    # 2*pi/(3*a*R) by two to obtain the larger endpoint's error lower bound.
    assert Fraction(2, 3)*Fraction(1, 4)*Fraction(1, 2) == Fraction(1, 12)
    print("exact coefficient signs, optical residual, rate powers and winding arithmetic")


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    lattice, arithmetic = [replay_landed_program(*entry) for entry in PROGRAMS]
    check_caps(lattice["disk_moments"])
    check_cone(lattice["disk_moments"])
    check_rate(arithmetic)


if __name__ == "__main__":
    main()
