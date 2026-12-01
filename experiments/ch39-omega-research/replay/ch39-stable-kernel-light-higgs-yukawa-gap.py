"""Exact checks for the torus Yukawa overlap and its spectral-gap bound."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path


REPLAY = Path(__file__).resolve().parent
STABLE = "ch39-rank-five-self-dual-stable-replacement.py"
STABLE_DIGESTS = {
    STABLE: "e68cd095e4789e87685767461b9d5b43ceff96bc461e260399dd9f08fa6d5fd6",
    "ch39-rank-five-self-dual-stable-replacement.md":
        "a9bfd154e8a5346f713762de5dcd197fe72770ec22a1259a6e29f533470679f1",
}
SHORT_DIRECTION = (0, 0, 1, -1)
HIGGS_LIMIT = 130
DIRAC_FLOOR = 1000


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def check_torus():
    # Central embedding diag(t^-2 I_3, t^3 I_2) and the tensor products.
    v, w = -2, 3
    q_q, q_u, q_d, q_h = v + w, 2 * v, -v, w
    assert (q_q, q_u, q_d, q_h) == (1, -4, 2, 3)
    assert q_q + q_u + q_h == q_q + q_d - q_h == 0
    assert 3 * v + 2 * w == 0

    def momentum_square(turns):
        return dot(turns, turns) + sum(turns)**2

    lift = (1, -2, 3, -4)
    phases = (F(0), F(1, 10), F(1, 2), F(97, 100), -F(13, 10), F(7, 2))
    for higgs_turns in phases:
        chi = tuple(higgs_turns * x / q_h for x in SHORT_DIRECTION)
        nearest = round(higgs_turns)
        n0 = tuple(nearest * x for x in SHORT_DIRECTION)
        delta = tuple(q_h * x - n for x, n in zip(chi, n0, strict=True))
        h2 = momentum_square(delta)
        assert h2 == 2 * (higgs_turns - nearest)**2 <= F(1, 2)

        # A coordinate outside this box is more than one turn from 3 chi.
        candidates = []
        for offset in product((-1, 0, 1), repeat=4):
            wave = tuple(n + k for n, k in zip(n0, offset, strict=True))
            distance2 = momentum_square(tuple(q_h * x - n for x, n in zip(chi, wave, strict=True)))
            assert distance2 >= h2
            if distance2 == h2:
                candidates.append(wave)
        assert len(candidates) == 1 + (h2 == F(1, 2))

        # With nabla_a = nabla_0 - 2 pi i a, U_n sends K_a to K_(a+n).
        for x, n, shift, k in zip(chi, n0, delta, lift, strict=True):
            assert -q_u * x - n == q_q * x + shift
            assert -q_d * x + n == q_q * x - shift
            lifted_x, lifted_n = x + k, n + q_h * k
            assert q_h * lifted_x - lifted_n == shift
            assert -q_u * lifted_x - lifted_n == -q_u * x - n + k
            assert -q_d * lifted_x + lifted_n == -q_d * x + n + k

    print("Charges (Q,U^c,D^c,H)=(1,-4,2,3); opposite shifts and common integral rebasing checked.")
    print("Native reciprocal norm: h^2/M_KK^2=2 dist(3d,Z)^2; six phases include nonzero winding and ties.")


def check_spin(algebra):
    transpose = algebra["transpose"]
    multiply = algebra["multiply"]
    identity = algebra["IDENTITY"]
    negative_identity = tuple(tuple(-entry for entry in row) for row in identity)
    zero = ((0, 0, 0, 0),) * 4

    # Real matrices for the basis (1,i,j,k) of H, with complex structure R_i.
    left_i = ((0, -1, 0, 0), (1, 0, 0, 0), (0, 0, 0, -1), (0, 0, 1, 0))
    left_j = ((0, 0, -1, 0), (0, 0, 0, 1), (1, 0, 0, 0), (0, -1, 0, 0))
    left_k = multiply(left_i, left_j)
    right_i = ((0, -1, 0, 0), (1, 0, 0, 0), (0, 0, 0, 1), (0, 0, -1, 0))
    right_j = ((0, 0, -1, 0), (0, 0, 0, -1), (1, 0, 0, 0), (0, 1, 0, 0))
    for unit in (right_i, right_j):
        assert multiply(unit, unit) == negative_identity
        assert multiply(transpose(unit), unit) == identity

    def add(left, right):
        return tuple(tuple(a + b for a, b in zip(l, r, strict=True)) for l, r in zip(left, right, strict=True))

    assert add(multiply(right_i, right_j), multiply(right_j, right_i)) == zero
    negative_left_k = tuple(tuple(-entry for entry in row) for row in left_k)
    clifford = (identity, left_i, left_j, negative_left_k)
    twice_identity = add(identity, identity)
    for index, left in enumerate(clifford):
        assert multiply(left, right_i) == multiply(right_i, left)
        assert multiply(left, right_j) == multiply(right_j, left)
        for other, right in enumerate(clifford):
            relation = add(multiply(transpose(left), right), multiply(transpose(right), left))
            assert relation == (twice_identity if index == other else zero)

    # A positively oriented orthonormal frame corresponds to (1,i,j,-k).
    def negative_spin_pair(i, j):
        return multiply(clifford[i], transpose(clifford[j]))

    assert add(negative_spin_pair(0, 1), negative_spin_pair(2, 3)) == zero
    assert negative_spin_pair(0, 2) == negative_spin_pair(1, 3)
    assert add(negative_spin_pair(0, 3), negative_spin_pair(1, 2)) == zero
    # Each Spin(8,C) half spin is exterior degrees of fixed parity in four variables.
    for degree in range(5):
        partner = 4 - degree
        sign_exponent = partner * (partner - 1) // 2 + degree * partner - degree * (degree - 1) // 2
        assert (degree - partner) % 2 == sign_exponent % 2 == 0
    print("Quaternionic conjugation, Weyl Clifford norm and self-dual chirality checked over Z; 8D complementary degrees have equal parity.")


def check_gap_numbers():
    ratio2 = 1 - F(HIGGS_LIMIT, DIRAC_FLOOR)**2
    assert ratio2 == F(9831, 10000)
    assert F(99151, 100000)**2 < ratio2 < F(99152, 100000)**2
    # Reference y_c/y_t and y_s/y_b from the public 1 TeV Yukawa table.
    assert F(311, 86160) < F(361, 100000)
    assert F(134, 7005) < F(1913, 100000)
    ratio_caps = (
        (F(1, 20), F(131)),
        (F(361, 100000), F(130001, 1000)),
        (F(1913, 100000), F(130024, 1000)),
    )
    for ratio_ceiling, claimed_gap_ceiling in ratio_caps:
        gap_ceiling2 = F(HIGGS_LIMIT**2) / (1 - ratio_ceiling**2)
        assert gap_ceiling2 < claimed_gap_ceiling**2
        assert ratio_ceiling**2 < ratio2
    print("At h<=130 GeV and a gap >=1000 GeV: ratio^2 >=9831/10000; sqrt in (0.99151,0.99152).")
    print("At h<=130 GeV: r<=1/20 forces both gaps <131 GeV; r<=361/100000 forces both <130.001 GeV.")
    print("Down-sector reference r<=1913/100000 forces both gaps <130.024 GeV.")


def check_witness(algebra):
    transpose = algebra["transpose"]
    multiply = algebra["multiply"]
    center = (F(5), F(0), F(0), F(0))
    shift = (-F(9, 5), F(12, 5), F(0), F(0))
    up, down = (tuple(a + sign * b for a, b in zip(center, shift, strict=True)) for sign in (1, -1))
    h2, center_gap2 = dot(shift, shift), dot(center, center)
    assert (h2, center_gap2) == (9, 25)
    orthonormal_center = algebra["IDENTITY"][1:]

    def overlap_gram(row):
        gap2 = dot(row, row)
        projection = tuple(
            tuple(int(i == j) - row[i] * row[j] / gap2 for j in range(4))
            for i in range(4)
        )
        assert multiply(projection, projection) == projection
        assert multiply((row,), projection) == ((0, 0, 0, 0),)
        return multiply(multiply(orthonormal_center, projection), transpose(orthonormal_center))

    for endpoint, gap2, sigma_min2 in ((up, 16, F(16, 25)), (down, 52, F(289, 325))):
        assert dot(endpoint, endpoint) == gap2
        gram = overlap_gram(endpoint)
        assert gram == ((sigma_min2, 0, 0), (0, 1, 0), (0, 0, 1))
        best_gap2 = max(center_gap2, gap2)
        assert sigma_min2 >= 1 - h2 / best_gap2
    assert dot(up, shift) == 0
    assert overlap_gram(up)[0][0] == 1 - h2 / center_gap2

    # A direct sum with a spectator can lower the full gap, preserving the quark compression.
    spectator_gap = F(1, 6)
    extended_basis = tuple(vector + (0,) for vector in orthonormal_center)
    for endpoint in (up, down):
        extended_rows = (endpoint + (0,), (0, 0, 0, 0, spectator_gap))
        assert multiply(extended_rows, transpose(extended_rows)) == (
            (dot(endpoint, endpoint), 0), (0, spectator_gap**2)
        )
        # This projection is diag(P_ker endpoint, 0) on the extended domain.
        extended_projection = tuple(
            tuple(int(i == j) - endpoint[i] * endpoint[j] / dot(endpoint, endpoint) for j in range(4)) + (0,)
            for i in range(4)
        ) + ((0, 0, 0, 0, 0),)
        compressed = multiply(multiply(extended_basis, extended_projection), transpose(extended_basis))
        assert compressed == overlap_gram(endpoint)
    print("Affine rank-three witness: h=3, gaps^2=(25,16,52), sigma_min^2=(16/25,289/325).")
    print("Upward endpoint attains the best-gap bound; a spectator gap of 1/6 preserves both quark Gram matrices.")


def check_rectangular_torus_witness(algebra):
    diagonal = (1, 1, 9, 1)
    metric = tuple(tuple(value * int(i == j) for j in range(4)) for i, value in enumerate(diagonal))
    flux = (1, 0, 0, 0, 0, 3)
    assert algebra["determinant"](metric) == 9
    star_numerator = algebra["rational_star"](metric)
    assert tuple(3 * entry for entry in algebra["apply"](star_numerator, flux)) == flux
    assert algebra["index"](flux) == 3
    print("Rectangular continuum witness: integral self-dual flux (1,0,0,0,0,3) has index 3.")


def main():
    for name, digest in STABLE_DIGESTS.items():
        if sha256((REPLAY / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Stable source differs from recorded bytes: {name}")
    stable = run_path(str(REPLAY / STABLE))
    stable["main"]()
    algebra = run_path(str(REPLAY / stable["ALGEBRA"]))
    check_torus()
    check_spin(algebra)
    check_gap_numbers()
    check_witness(algebra)
    check_rectangular_torus_witness(algebra)
    print("Exact arithmetic replay passed.")


if __name__ == "__main__":
    main()
