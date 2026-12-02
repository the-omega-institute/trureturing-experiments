#!/usr/bin/env python3
"""Replay the input certificates, Clifford signs and full KK mass bounds."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, ctx, fmpq, fmpq_mat


REPLAY = Path(__file__).resolve().parent
COLOR = "ch39-light-periodic-higgs-positive-color-forces-quark-gap"
OVERLAP = "ch39-stable-kernel-light-higgs-yukawa-gap"
INPUT_BOX = "ch39-four-site-physical-cap-window.py"
SOURCES = {
    f"{COLOR}.md": "b99345dcdbb4a4c2fd147d8f40d876a0285b0fb0f26dc20093e6a51e3cb73b6c",
    f"{COLOR}.py": "b3694616907cb82ffa90e4431d00435e0fc83d3961d1d485366031762c976d53",
    f"{OVERLAP}.md": "e420dfdc1b08329a8410b30c99d77911db3a0046f1b20803c58ea4866500d80c",
    f"{OVERLAP}.py": "115eade91aebc556c473784eff6bee6d9f68624e0e6f7104dcb4de70be7c2d33",
    "ch39-native-dirac-tower-gauge-threshold-projection.md":
        "8c5c37b443e3bbff032869bbe9075072111882a9398945a66a76c13db7b4d5aa",
    INPUT_BOX: "6a0b5494f04defb7090b45f101d769bf91a49377adf195de161fbfb2f2149317",
}


def identity(size):
    return [[int(row == col) for col in range(size)] for row in range(size)]


def adjoint(matrix):
    return matrix.conjugate().transpose()


def tensor(left, right):
    return acb_mat([
        [left[i, j] * right[k, l] for j in range(left.ncols()) for l in range(right.ncols())]
        for i in range(left.nrows()) for k in range(right.nrows())
    ])


def check_lorentz_scalar():
    imaginary = acb(0, 1)
    unit = acb_mat(identity(2))
    pauli_x = acb_mat([[0, 1], [1, 0]])
    pauli_y = acb_mat([[0, -imaginary], [imaginary, 0]])
    pauli_z = acb_mat([[1, 0], [0, -1]])
    gamma_4d = [tensor(pauli_x, unit)] + [
        tensor(imaginary * pauli_y, pauli) for pauli in (pauli_x, pauli_y, pauli_z)
    ]
    gamma_5 = imaginary * gamma_4d[0] * gamma_4d[1] * gamma_4d[2] * gamma_4d[3]
    assert gamma_5 == -tensor(pauli_z, unit)

    j_inner = -imaginary * pauli_y
    left_i = imaginary * pauli_z
    internal_c = []
    for left in (unit, left_i, j_inner, -left_i * j_inner):
        upper = -adjoint(left)
        internal_c.append(acb_mat([
            [0, 0, upper[0, 0], upper[0, 1]],
            [0, 0, upper[1, 0], upper[1, 1]],
            [left[0, 0], left[0, 1], 0, 0],
            [left[1, 0], left[1, 1], 0, 0],
        ]))

    gamma = [tensor(matrix, acb_mat(identity(4))) for matrix in gamma_4d]
    gamma += [tensor(gamma_5, clifford) for clifford in internal_c]
    grading = tensor(gamma_5, tensor(pauli_z, unit))
    charge_conjugation = tensor(imaginary * gamma_4d[2], tensor(unit, j_inner))
    unit_8d = acb_mat(identity(16))
    zero_8d = acb_mat(16, 16)
    assert grading * grading == unit_8d
    assert charge_conjugation * charge_conjugation.conjugate() == -unit_8d
    assert charge_conjugation * grading.conjugate() == -grading * charge_conjugation
    for index, matrix in enumerate(gamma):
        assert grading * matrix == -matrix * grading
        assert charge_conjugation * matrix.conjugate() == -matrix * charge_conjugation
        for other_index, other in enumerate(gamma):
            expected = (2 if index == 0 else -2) * unit_8d if index == other_index else zero_8d
            assert matrix * other + other * matrix == expected
    pairing = adjoint(charge_conjugation) * gamma[0]
    assert pairing == pairing.transpose()
    assert adjoint(pairing) * pairing == unit_8d
    assert grading.transpose() * pairing == pairing * grading
    print("Cl(1,7): charge conjugation reverses 8D chirality and the scalar bilinear is symmetric on each original Weyl sector.")


def check_full_finite_witness():
    # Q and X Weyl rows are (5,0,0,0) and (16/5,12/5,0,0).
    # In right-to-left order the completed mass map has y=1.
    a, b = fmpq(16, 5), fmpq(12, 5)
    assert a*a + b*b == 16
    assert (5-a)**2 + b*b == 9
    mass = fmpq_mat([
        [5, 1, 0, 0, 0],
        [0, 0, 1, 0, 0],
        [0, 0, 0, 1, 0],
        [0, 0, 0, 0, 1],
        [1, -a, -b, 0, 0],
    ])
    square = mass.transpose() * mass
    assert square == fmpq_mat([
        [26, 5-a, -b, 0, 0],
        [5-a, 1+a*a, a*b, 0, 0],
        [-b, a*b, 1+b*b, 0, 0],
        [0, 0, 0, 1, 0],
        [0, 0, 0, 0, 1],
    ])
    coupled = fmpq_mat([[square[row, col] for col in range(3)] for row in range(3)])
    unit = fmpq_mat(identity(3))
    for bound, sign in ((fmpq(16, 25), 1), (fmpq(13, 20), -1), (fmpq(1), -1)):
        shifted = coupled - bound * unit
        assert shifted[0, 0] > 0
        assert shifted[0, 0]*shifted[1, 1] - shifted[0, 1]**2 > 0
        assert sign * shifted.det() > 0
    print("Full finite scalar witness: 16/25 < lightest mass squared < 13/20, with two other light masses equal to 1.")

    # With the same sign on both Dirac blocks at h=0, heavy rows can cross y.
    amplitude = fmpq(3000)
    for light in (fmpq(1, 1000), fmpq(1), fmpq(150)):
        tower_mass = amplitude + light
        equal_sign = fmpq_mat([[tower_mass, amplitude], [amplitude, tower_mass]])
        assert (equal_sign - light * fmpq_mat(identity(2))).det() == 0
        assert equal_sign[0, 0] + equal_sign[1, 1] == light + (2*amplitude + light)
    print("Independent mirror sign at h=0: y=3000 gives heavy-origin masses 0.001, 1, 150 GeV.")


def check_uniform_bounds():
    gap = Fraction("2618.46559")
    momentum = Fraction(130)
    ratio_squared = 1 - (momentum / gap)**2
    assert Fraction(".99876680")**2 < ratio_squared < Fraction(".99876681")**2
    opposite_gap = gap - momentum
    fourth_squared = opposite_gap**2 - (momentum/2)**2
    assert Fraction("2487.61652")**2 < fourth_squared < Fraction("2487.61653")**2

    inputs = run_path(str(REPLAY / INPUT_BOX))
    centers = [Fraction(entry) for entry in inputs["CENTERS"][:6]]
    widths = [Fraction(entry) for entry in inputs["WIDTHS"][:6]]
    low = [center - width for center, width in zip(centers, widths, strict=True)]
    high = [center + width for center, width in zip(centers, widths, strict=True)]
    assert min(low) > 0
    vev = Fraction("246.22")
    for first, mass_ceiling, ratio_ceiling, broad_ceiling, amplitude_ceiling in (
        (0, Fraction(151), Fraction(".00369"), Fraction(180), Fraction("180.223")),
        (3, Fraction("2.46"), Fraction(".01947"), Fraction(5), Fraction("5.007")),
    ):
        assert high[first] < low[first + 1] < high[first + 1] < low[first + 2]
        assert high[first + 1] / low[first + 2] < ratio_ceiling
        assert ratio_ceiling**2 < ratio_squared
        assert (vev * high[first + 2])**2 / 2 < mass_ceiling**2
        assert mass_ceiling < broad_ceiling
        assert broad_ceiling**2 < amplitude_ceiling**2 * ratio_squared
        assert amplitude_ceiling * momentum < opposite_gap**2
    print("At y>0, all scalar masses satisfy m/y > 0.99876680, and each of the three light masses is at most y.")
    print("For all y, m4 > 2487.61652 GeV. A mass <=180 (<=5) GeV implies y<180.223 (<5.007) GeV.")
    print("1 TeV input box: c/t < 0.00369 and s/b < 0.01947. At v=246.22 GeV, t<151 and b<2.46 GeV.")


def main():
    ctx.prec = 192
    ctx.threads = 1
    for name, expected in SOURCES.items():
        if sha256((REPLAY / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Fixed source differs from recorded bytes: {name}")
    print(f"Fixed full-KK inputs: {len(SOURCES)} SHA-256 matches")
    run_path(str(REPLAY / f"{COLOR}.py"), run_name="__main__")
    run_path(str(REPLAY / f"{OVERLAP}.py"), run_name="__main__")
    check_lorentz_scalar()
    check_full_finite_witness()
    check_uniform_bounds()
    print("Full KK arithmetic replay passed.")


if __name__ == "__main__":
    main()
