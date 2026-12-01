"""Finite checks for the half-turn real-structure Yukawa argument."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
CROSSING = "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test"
WEYL = "ch39-stable-kernel-light-higgs-yukawa-gap"
SOURCES = {
    CROSSING + ".md": "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    CROSSING + ".py": "57206dc38c2cb87320a221101c19550680a1054c374e827ef1b48709434d4957",
    WEYL + ".md": "e420dfdc1b08329a8410b30c99d77911db3a0046f1b20803c58ea4866500d80c",
    WEYL + ".py": "115eade91aebc556c473784eff6bee6d9f68624e0e6f7104dcb4de70be7c2d33",
    "ch39-light-yukawa-magnetic-targets.md": "bdcd239b501e9e60a5f0cfe37bd7ab53b71a9b5bfe25b6f834a7ecb0e3028e50",
    "ch39-published-gauge-inputs.py": "12ec53b336776dc3eb6e0a6c2b86d2003f6ac0fb6bab23ddb1e7278a4226a353",
}


def multiply(left, right):
    return tuple(
        tuple(sum(x * y for x, y in zip(row, col, strict=True)) for col in zip(*right))
        for row in left
    )


def conjugate(matrix):
    return tuple(tuple(x.conjugate() for x in row) for row in matrix)


def adjoint(matrix):
    return tuple(zip(*conjugate(matrix)))


def subtract(left, right):
    return tuple(tuple(x - y for x, y in zip(a, b, strict=True))
                 for a, b in zip(left, right, strict=True))


def check_roles_and_waves():
    e = (0, 0, 1, -1)
    spin = (F(0), F(0), F(1, 2), F(1, 2))

    def role(q):
        return tuple((s + F(q, 2) * x) % 1 for s, x in zip(spin, e, strict=True))

    odd, even = (0, 0, 0, 0), (0, 0, F(1, 2), F(1, 2))
    assert [role(q) for q in (1, -3)] == [odd] * 2
    assert [role(q) for q in (-4, 2, 6, 4, -2, -6)] == [even] * 6
    assert 1 - 4 + 3 == 1 + 2 - 3 == -3 + 6 - 3 == 0

    # Q[n] is a sum of nonnegative squares. Every minimizer with Q <= 1/2
    # must be coordinatewise nearest; the sum-of-coordinates square must vanish.
    scalar_turns = tuple(F(3, 2) * x for x in e)
    choices = ((0,), (0,), (1, 2), (-2, -1))
    minima = []
    for wave in product(*choices):
        delta = tuple(a - n for a, n in zip(scalar_turns, wave, strict=True))
        square = sum(x*x for x in delta) + sum(delta)**2
        assert square >= F(1, 2)
        if square == F(1, 2):
            minima.append(wave)
    assert sorted(minima) == [e, tuple(2*x for x in e)]
    assert tuple(3*x - n for x, n in zip(e, minima[0], strict=True)) == minima[1]
    print("Half-turn total roles 0 and e/2; two scalar minima n=e,2e, energy square=1/2.")


def check_real_structure():
    # In complex symplectic unit frames j_spin=J K, j_flavor=J K.
    # The tensor is (J tensor J) K, with only one total conjugation.
    j = ((0, -1), (1, 0))
    assert multiply(j, j) == ((-1, 0), (0, -1))
    real_form = tuple(tuple(j[a][c] * j[b][d] for c, d in product(range(2), repeat=2))
                      for a, b in product(range(2), repeat=2))
    identity = tuple(tuple(int(a == b) for b in range(4)) for a in range(4))
    assert multiply(real_form, real_form) == multiply(adjoint(real_form), real_form) == identity
    print("Symplectic spin/flavor tensors: each j^2=-1, total antiunitary square=+1.")


def check_cp_counterexample():
    # Nine sites (i,j), left and right real orthonormal modes delta_i/sqrt(3)
    # and delta_j/sqrt(3). A common scalar h(i,j)=3 A_ij gives exactly A,
    # and the conjugate scalar gives its conjugate. Rescaling h is immaterial.
    a = ((1, 1j, 1j), (0, 2, 1j), (0, 0, 3))
    sites = tuple(product(range(3), repeat=2))
    profile = tuple(3*a[i][j] for i, j in sites)
    # Unnormalized indicator modes have Gram 3 I. The two sqrt(3)
    # normalizations give factor 1/3, cancelled by the profile factors.
    left = tuple(tuple(int(i == p) for p, q in sites) for i in range(3))
    right = tuple(tuple(int(j == q) for p, q in sites) for j in range(3))
    gram = tuple(tuple(3*int(i == j) for j in range(3)) for i in range(3))
    assert multiply(left, adjoint(left)) == multiply(right, adjoint(right)) == gram

    def overlap(scalar):
        # Here each integer numerator is divisible by 3.
        return tuple(tuple(sum(left[i][k]*scalar[k]*right[j][k] for k in range(9))/3
                           for j in range(3)) for i in range(3))

    up = overlap(profile)
    down = overlap(tuple(x.conjugate() for x in profile))
    assert up == a and down == conjugate(up)
    h_up, h_down = multiply(up, adjoint(up)), multiply(down, adjoint(down))
    assert h_down == conjugate(h_up)
    commutator = subtract(multiply(h_up, h_down), multiply(h_down, h_up))
    cube = multiply(multiply(commutator, commutator), commutator)
    trace = sum(cube[i][i] for i in range(3))
    # Every entry is a small Gaussian integer, exactly represented by
    # Python complex doubles throughout these products.
    assert trace == -39744j
    assert overlap(tuple(x.real for x in profile)) == conjugate(overlap(tuple(x.real for x in profile)))
    print(f"Nine-site real overlap witness: H_down=conj(H_up), tr([H_up,H_down]^3)={trace.imag:.0f}i.")


def check_shape_distance():
    # The nine centers are those in the fixed light-Yukawa report.
    # The widths are the last nine in published-gauge-inputs.py.
    centers = tuple(map(F, ("0.00000615", "0.00311", "0.8616",
                            "0.0000135", "0.000268", "0.01401",
                            "0.0000028227", "0.00059465", "0.010101")))
    widths = tuple(map(F, (".00000014", ".00005", ".0043",
                           ".0000002", ".000003", ".00009",
                           ".0000000006", ".00000013", ".000002")))
    low = tuple(c - w for c, w in zip(centers, widths, strict=True))
    high = tuple(c + w for c, w in zip(centers, widths, strict=True))
    ratios = []
    for start in (0, 3, 6):
        assert 0 < low[start] <= high[start] < low[start+1] <= high[start+1] < low[start+2]
        ratios.append((low[start+1]/high[start+2], high[start+1]/low[start+2]))
    # Exact fractions certify gaps in the second singular value divided by
    # the largest. Sup-norm shape distance is at least that coordinate gap.
    for name, first, second, floor in (
        ("u,d", 0, 1, F(".0151")),
        ("d,e", 1, 2, F(".03937")),
        ("u,e", 0, 2, F(".05515")),
    ):
        gap = ratios[second][0] - ratios[first][1]
        assert gap > floor
        print(f"Shape gap ({name}) >= {gap} > {float(floor):.5f}")
    worst = (ratios[2][0] - ratios[0][1])/2
    assert worst > F(".02757")
    print(f"Common shape minimax error >= {worst} > .02757")


def main():
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    run_path(str(HERE / (CROSSING + ".py")))["main"]()
    run_path(str(HERE / (WEYL + ".py")))["main"]()
    check_roles_and_waves()
    check_real_structure()
    check_cp_counterexample()
    check_shape_distance()
    print("Half-turn Yukawa finite replay passed.")


if __name__ == "__main__":
    main()
