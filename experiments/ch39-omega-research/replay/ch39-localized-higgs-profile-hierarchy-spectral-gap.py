"""Exact arithmetic for the native torus cutoff and overlap bounds."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path


REPLAY = Path(__file__).resolve().parent
PLANE_WAVE = "ch39-stable-kernel-light-higgs-yukawa-gap"
SOURCES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-stable-nahm-quantum-metric-ckm.md":
        "61dea9f4ac4cc34479ce5afd0231370e4ef06c2502a3ed379d1c78a465ab68ed",
    f"{PLANE_WAVE}.md":
        "e420dfdc1b08329a8410b30c99d77911db3a0046f1b20803c58ea4866500d80c",
    f"{PLANE_WAVE}.py":
        "115eade91aebc556c473784eff6bee6d9f68624e0e6f7104dcb4de70be7c2d33",
}


def check_cutoff():
    max_radius = F(1, 10)
    # Squared lower bound for the injectivity radius of G_0.
    assert (2 * max_radius) ** 2 < F(1, 20)
    # In units of pi^2, B_(2r) has volume 8*r^4, and the shell
    # B_(2r) minus B_r has volume (15/2)*r^4.
    ball_factor = F(2**4, 2)
    shell_factor = F(2**4 - 1, 2)
    slope_bound = F(1, 1) / (F(7, 4) - F(5, 4))
    gradient_factor = shell_factor * slope_bound**2
    assert (ball_factor, gradient_factor) == (8, 30)

    # V=1/sqrt(5) > 2/5; pi^2 < (22/7)^2 < 10.
    assert F(2, 5) ** 2 < F(1, 5)
    assert F(22, 7) ** 2 < 10
    denominator = F(2, 5) - ball_factor * 10 * max_radius**4
    assert denominator > F(3, 8)
    assert gradient_factor / (4 * F(3, 8)) == 20
    assert ball_factor * 10 / F(2, 5) == 200

    # These choices only illustrate the algebra once M has been chosen.
    # They impose no numerical value on the unknown native Dirac gap.
    for scale in (10**3, 10**6, 10**16):
        radius = F(20, scale)
        short_turns = F(20, scale)  # chi = short_turns*(dx3-dx4)/3
        assert radius <= max_radius
        assert short_turns < F(1, 2)
        phase_square = 2 * short_turns**2
        rayleigh_bound = scale**2 * (phase_square + 20 * radius**2)
        assert rayleigh_bound == 8800 < 130**2
    # The logarithmic shell used in the gap estimate has integral |d kappa|^4
    # equal to 2*pi^2/log(b/a)^3, from the Euclidean sphere area.
    assert 4 * F(1, 2) == 2
    assert 1 - F(1, 16) > F(7, 8) ** 2
    assert F(1, 2) < (F(7, 8) - F(1, 8)) ** 2

    print("Cutoff: r<=1/10, integral |df|^2<=30*pi^2*r^2; m_R^2<=M^2*(delta^2+20*r^2).")
    print("Conditional scale example: r=20/M, 3*chi=(20/M)*(dx3-dx4), m_R^2<=8800 GeV^2.")


def check_overlap():
    # Rational compression with a nonzero core/bubble off-diagonal entry.
    low, middle, high = F(1, 10000), F(99, 100), F(199, 200)
    cosine, sine = F(9999, 10001), F(200, 10001)
    major = high * cosine**2 + low * sine**2
    bubble = high * sine**2 + low * cosine**2
    cross = (high - low) * cosine * sine
    assert cosine**2 + sine**2 == 1
    assert major + bubble == low + high
    assert major * bubble - cross**2 == low * high
    assert 0 < low < middle < high < 1

    core_deficit = (1 - major) + (1 - middle)
    tail_bound = bubble
    assert low <= tail_bound
    assert 1 - core_deficit <= middle <= high <= 1
    assert cross**2 <= tail_bound
    assert tail_bound < F(1, 1000)
    assert core_deficit < F(2, 100)

    # At zero displacement, flooring the profile gives an exact target ratio.
    ratio = F(1, 100)
    floor = (ratio * high - low) / (1 - low - ratio * (1 - high))
    assert 0 < floor < 1
    assert floor + (1 - floor) * low == ratio * (floor + (1 - floor) * high)
    assert floor == F(197, 19997)
    print("Exact compression eigenvalues: (1/10000,99/100,199/200); floor 197/19997 gives ratio 1/100.")

    # Limiting core overlap at either endpoint, under the full gap and light budgets.
    full_gap, scalar_ceiling = 1000, 130
    core_bound_squared = 1 - F(scalar_ceiling**2, 2 * full_gap**2)
    assert core_bound_squared == F(19831, 20000) > F(9957, 10000) ** 2
    assert F(1, 100) ** 2 < core_bound_squared
    print("Fixed admissible nonzero phase: both limiting large singular values >=sqrt(19831/20000)>0.9957.")


def main():
    for name, digest in SOURCES.items():
        assert sha256((REPLAY / name).read_bytes()).hexdigest() == digest, name
    print(f"Verified {len(SOURCES)} fixed input SHA-256 digests.")
    run_path(str(REPLAY / f"{PLANE_WAVE}.py"))["check_torus"]()
    check_cutoff()
    check_overlap()


if __name__ == "__main__":
    main()
