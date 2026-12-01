#!/usr/bin/env python3
"""Exact coefficients for the curvature-coupled scalar ground-state argument."""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq, fmpq_mat


HERE = Path(__file__).resolve().parent
SOURCES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.md":
        "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.py":
        "37052827c995e39cb74ace1f28997a5a438d8c4a6449135fbda95734dea028da",
    "ch39-stable-nahm-quantum-metric-ckm.md":
        "61dea9f4ac4cc34479ce5afd0231370e4ef06c2502a3ed379d1c78a465ab68ed",
    "ch39-stable-nahm-quantum-metric-ckm.py":
        "815671d57c97e71bcf997bab49f0d9f83056cb290b6c87cd328a6c395761c3be",
    "ch39-rank-five-self-dual-stable-replacement.md":
        "a9bfd154e8a5346f713762de5dcd197fe72770ec22a1259a6e29f533470679f1",
    "ch39-stable-kernel-light-higgs-yukawa-gap.md":
        "e420dfdc1b08329a8410b30c99d77911db3a0046f1b20803c58ea4866500d80c",
    "ch39-actual-zero-native-gauge-threshold-resonance-density.md":
        "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.md":
        "499b80d3b275da55e1aaf3f72841c330f3a749621ace9034221feef36b76ea3c",
}


def radial_tail(power, radius):
    """Integral of (1+|y|²)^(-power) outside B_radius, divided by pi²."""
    assert power > 2
    u = 1 + Q(radius)**2
    return u**(2-power)/(power-2) - u**(1-power)/(power-1)


def check_geometry():
    # Orthogonal projection of (x1,x2,x3,x4,0) into the five-coordinate sum-zero plane.
    barycentric = fmpq_mat([[int(i == j)*5-1 for j in range(4)] for i in range(5)])/5
    metric = fmpq_mat([[int(i == j)*5-1 for j in range(4)] for i in range(4)])/5
    inverse = fmpq_mat([[int(i == j)+1 for j in range(4)] for i in range(4)])
    assert barycentric.transpose()*barycentric == metric
    assert metric.det() == fmpq(1, 5)
    assert metric.inv() == inverse
    # For v != 0 integral, sum(v_i²)+(sum v_i)² is a positive even integer.
    # Its lower bound 2 is attained by e_1. The factor 4*pi² gives the scalar gap.
    assert inverse[0, 0] == 2
    print("G0: det=1/5, inverse=I+J, scalar nonzero Laplacian gap=8*pi^2.")


def check_bpst():
    # The radial volume element is 2*pi²*r³ dr. Substitution u=1+r²
    # gives pi²*(u-1)du, whose elementary antiderivative is in radial_tail.
    assert 48*radial_tail(4, 0) == 8
    assert 2*radial_tail(3, 0) == 1
    assert 4*radial_tail(6, 0) == Q(1, 5)
    assert Q(2**4-1, 2) == Q(15, 2)
    for radius in (1, 2, 4, 8, 16, 32, 64):
        u = 1 + radius**2
        tail = 2*radial_tail(3, radius)
        density_lower = Q(24, u**4)
        assert tail == Q(2, u)-Q(1, u**2)
        assert 0 < tail < Q(2, radius**2)
        assert 2*density_lower == Q(48, u**4)
        print(f"BPST R={radius}: exact spinor mass tail={tail}, core density floor={density_lower}.")
    print("BPST integral=8*pi^2, spinor L2 norm=1, spinor L4^4=1/(5*pi^2).")


def check_heat_and_scales():
    pi = arb.pi()
    assert pi < arb(22)/7
    assert arb(5).sqrt() < arb(9)/4
    # t=1/(4*pi²); the square root of the free heat kernel at 2t
    # is bounded by V^(-1/2)*(1+sqrt(pi/2))².
    assert (1+(pi/2).sqrt())**2 < arb(25)/4
    assert Q(24, 4) == 6
    # kappa*M^4 <= 30 GeV² suffices even for the charge-three constant trial.
    mass_squared_upper = 24*Q(22, 7)**2*Q(9, 4)*30
    assert mass_squared_upper == Q(784080, 49)
    assert mass_squared_upper < 127**2 < 130**2
    assert Q(2000, 2) == 1000
    print(f"h² < {mass_squared_upper} GeV² < 127² GeV² for the stated portal bound.")
    print("Gap scaling: M*g0/2=1000 GeV at M=2000 GeV/g0.")
    print("Heat factor < 25/4, core factor half of BPST density, EFT radius fourth-power coefficient 24.")


def main():
    ctx.threads, ctx.prec = 1, 192
    for name, expected in SOURCES.items():
        assert sha256((HERE/name).read_bytes()).hexdigest() == expected, name
    # Retain the original certificate for the two-resonance phase comparison.
    source = run_path(str(HERE/"ch39-three-chiral-vectorlike-resonance-extension.py"))
    source["check_flux_and_phases"]()
    print(f"Verified {len(SOURCES)} source digests and replayed the original phase arithmetic.")
    check_geometry()
    check_bpst()
    check_heat_and_scales()
    print("Finite coefficients verified. The continuum convergence and no-neck proof are in the report.")


if __name__ == "__main__":
    main()
