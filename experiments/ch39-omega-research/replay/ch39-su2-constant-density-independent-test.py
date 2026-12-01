#!/usr/bin/env python3
"""Exact replay for the component signs, Hodge lattice and gap constants."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
CARTAN = "ch39-three-family-cartan-native-metric-discriminant.py"
SOURCES = {
    CARTAN: "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-native-nonabelian-instanton-three-modes.md":
        "4fc117aa8156f521cc03b3fdb782bf1bbfa5f02b196ecb3bc101f5c21fed5c31",
}
SD = (
    (1, 0, 0, 0, 0, 1),
    (0, 1, 0, 0, -1, 0),
    (0, 0, 1, 1, 0, 0),
)
CYCLES = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
ZERO = (0, 0, 0)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def cross(left, right):
    return tuple(left[j] * right[k] - left[k] * right[j] for _, j, k in CYCLES)


def diagonal(*entries):
    return tuple(
        tuple(value if i == j else 0 for j in range(len(entries)))
        for i, value in enumerate(entries)
    )


def check_components(algebra):
    skew = tuple(map(algebra["skew"], SD))
    for columns in product(zip(*diagonal(1, 1, 1)), repeat=3):
        cofactor = tuple(cross(columns[j], columns[k]) for _, j, k in CYCLES)
        curvature = tuple(
            tuple(
                tuple(sum(skew[a][i][j] * columns[a][b] for a in range(3))
                      for b in range(3))
                for j in range(4)
            )
            for i in range(4)
        )
        # Here F = theta_i M_i/sqrt(2) and [T_a,T_b] = sqrt(2) eps_ab^c T_c.
        # The factors on 2 sum_k [F_ki,F_kj] then give Delta_A M = 4 cof M.
        for i, j in algebra["PAIRS"]:
            terms = (cross(curvature[k][i], curvature[k][j]) for k in range(4))
            actual = tuple(2 * sum(values) for values in zip(*terms))
            expected = tuple(
                4 * sum(skew[a][i][j] * cofactor[a][b] for a in range(3))
                for b in range(3)
            )
            assert actual == expected
        d = algebra["determinant"](tuple(zip(*columns)))
        assert sum(dot(column, q) for column, q in zip(columns, cofactor)) == 3 * d
    print("component_cofactor_factor=4 scalar_half_laplacian_det_factor=12")


def check_formal_jets():
    x = (-8, -1, -1)
    h0 = diagonal(-Q(1, 4), 1, 1)
    h1 = (ZERO, (0, 0, -1), (0, 1, 0))
    h2 = ((0, 0, -Q(1, 4)), ZERO, ZERO)
    h3 = (ZERO, ZERO, ZERO)
    jets = (h0, h1, h2, h3)

    for a in range(3):
        p, q, r, t = (h[a] for h in jets)
        assert (-q[0]-r[1]-t[2], p[0]-r[2]+t[1],
                p[1]+q[2]-t[0], p[2]-q[1]+r[0]) == ZERO + (0,)
    assert all(sum(x[i] * h[i][i] for i in range(3)) == 0 for h in jets)
    norm2 = sum(dot(row, row) for h in jets for row in h)
    hessian = 2 * sum(
        x[i] * (h[j][j] * h[k][k] - h[j][k] * h[k][j])
        for h in jets for i, j, k in CYCLES
    )
    scale2 = -12 * x[0] * x[1] * x[2] / norm2
    laplacian = 4 * sum((x[j] * x[k])**2 for _, j, k in CYCLES) + scale2 * hessian
    assert (norm2, hessian, scale2, laplacian) == (Q(33, 8), -31, Q(256, 11), -Q(2260, 11))
    print(f"formal_jet_norm2={norm2} scale2={scale2} det_hessian={hessian} lap_det={laplacian}")


def check_bpst(algebra):
    skew = tuple(map(algebra["skew"], SD))
    radial_columns = tuple(tuple(form[i][0] for form in skew) for i in range(4))
    readings = []
    for s in (Q(0), Q(2, 5), Q(1)):
        b = 1 / (s + 1)
        for i, j in algebra["PAIRS"]:
            bracket = cross(radial_columns[i], radial_columns[j])
            for a, form in enumerate(skew):
                # At x=(sqrt(s),0,0,0), compute F_ij^a / sqrt(2).
                exterior = -2*b*form[i][j] - 2*s*b*b * (
                    (i == 0)*form[j][0] - (j == 0)*form[i][0]
                )
                assert exterior + 2*s*b*b*bracket[a] == -2*b*b*form[i][j]
        d_s = 384 / (s + 1)**7
        d_ss = -2688 / (s + 1)**8
        laplacian = 4*s*d_ss + 8*d_s
        assert laplacian == 1536 * (2 - 5*s) / (s+1)**8
        readings.append((laplacian > 0) - (laplacian < 0))
    assert readings == [1, 0, -1]
    print("BPST_r_squared=0,2/5,1 determinant_laplacian_sign=+,0,-")


def check_hodge(algebra):
    determinant = algebra["determinant"]
    apply = algebra["apply"]
    identity = algebra["IDENTITY"]
    g0 = tuple(tuple(v - Q(1, 5) for v in row) for row in identity)
    inverse_g0 = tuple(tuple(v + 1 for v in row) for row in identity)
    numerator = algebra["rational_star"](g0)
    assert determinant(g0) == Q(1, 5)
    assert algebra["multiply"](g0, inverse_g0) == identity
    assert all(v.denominator == 1 for row in numerator for v in row)
    assert algebra["multiply"](numerator, numerator) == diagonal(*([5] * 6))
    assert apply(numerator, (1, 0, 0, 0, 0, 0)) == (0, 1, -1, 1, -1, 3)
    assert not algebra["is_rational_square"](5)
    print("native_det_g=1/5 hodge_numerator_integral=True hodge_numerator_square=5I")

    for m in (1, 2, 3):
        metric = diagonal(1, 1, m, m)
        flux = (1, 0, 0, 0, 0, m)
        star = algebra["rational_star"](metric)
        assert determinant(metric) == m*m
        assert tuple(m * v for v in apply(star, flux)) == flux
        assert algebra["index"](flux) == m
        assert not any(sum(algebra["stress"](metric, algebra["inverse"](metric), flux), ()))
    print("rational_Hodge_example_charges=2,4,6")


def check_gap_constants():
    # Use 3 < pi < sqrt(10), 2 < sqrt(5) < 3 and e < 3.
    assert Q(9, 2) * Q(7, 8)**2 / 8**4 > Q(1, 2**12)
    assert Q(2 * 3 * 15, 8 * 9) < 2
    assert 5 < Q(5, 2)**2
    assert 2 * Q(5, 2) * (Q(5, 2) + 5) < 40
    assert 4 * 10 * 2 < 100
    assert 8 * 9 * 2 > 12
    # E_k < 2^7 k, S_bar < 2^8 k, B <= 2^8 k.
    assert 8 * 10 < 2**7
    assert 8 * 10 * 3 < 2**8
    assert 16 * 10 * 2**8 < (2**8)**2
    # C <= 2^13 k, b >= 2^(-32768*k-12), K <= 2^29 k^2.
    assert 24 * 2**8 < 2**13
    assert 2 * (2 * 2**13) == 2**15
    assert 8**2 * 10 < 2**10
    assert 2 * 8**4 * (2**8)**2 == 2**29
    # h >= 2^-16/k, eta >= 2^(-32768*k-58)/k^3.
    assert 80 * 2**9 < 2**16
    eta_exponent = 12 + 16 + 30
    assert eta_exponent == 58
    # L <= 2^33 k^3 and the L1 gap exponent.
    assert (2 * 2**8)**2 * 12 * 2**29 * 2**8 * 2**7 <= (2**33)**2
    assert 5 * 2**15 == 163840
    assert 5 * eta_exponent + 4 * 34 + 7 == 433
    assert 5 * 3 + 4 * 3 + 1 == 28
    print("normalized_L1_lower_bound=2^(-163840*k-433)*k^(-28), k>=1")


def main():
    for filename, digest in SOURCES.items():
        if sha256((HERE / filename).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Fixed input hash mismatch: {filename}")
    algebra = run_path(str(HERE / CARTAN))
    print(f"fixed_input_hashes_verified={len(SOURCES)}")
    check_components(algebra)
    check_formal_jets()
    check_bpst(algebra)
    check_hodge(algebra)
    check_gap_constants()


if __name__ == "__main__":
    main()
