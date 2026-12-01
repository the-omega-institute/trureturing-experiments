"""Outward-ball replay for fixed-Yukawa empty-site variations at positive zero 43."""

from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path

import flint
import numpy as np
from flint import acb, acb_mat, arb, ctx, fmpq


REVISION = "094757d102fa9130d1137483e5f1458e29a17e38"
SIGMA_FLOOR = fmpq(3867, 10**7)
SITE_SIGMA_FLOOR = fmpq(1, 100)
SOURCE_HASHES = {
    "ch39-shell-gw-quartic-spectral-action.py": "5a419ab1427bbda5be62e35f8f74c6deb1218c65be06a757e27674bb332e7c58",
    "ch39-shell-gw-sextic-spectral-mode.py": "adb45f15e2cfd6e44fc68f49490175aaaa78c729e8335efa9121f95162581943",
    "ch39-shell-gw-higgs-low-band.py": "7eb40030690f993c516d2a23a4ba2e180eb18c7443cfeb8c2231d1698d0fbeaa",
    "ch39-shell-gw-local-yukawa.py": "759bbcaaf1c842b498ef42fb5cd0087b3feaa144229bcedebf36c7fae65587e7",
    "ch39-shell-gw-selected-zero.py": "d32442c38dd2c1ff3d4a77c2fffde80e19dba8647e3fb104af615b441b26afbc",
    "ch39-shell-gw-charge-conjugation.py": "4f442c6b7c12e86891455bd68bb6655a3653a7c698af58439c8c6418bf13dc80",
    "ch39-shell-gw-symmetric-links.py": "e3a3dbebdc533b05e08a051df4208d059ea6b83d3e71f53fa780237c3d2ad5ba",
    "ch39-shell-gw-rh-flavor.py": "d00496b20dd04f5b707c34338b8ef57c91e48755bb85755f3b492313ed6bae21",
    "ch39-shell-gw-chiral-pair.py": "b1335e40a1316b9b7d82b4db9cce508c3e295beedc7270fdb3e816fb04548eaa",
    "ch39-shell-gw-face-flux.py": "d9febef4d53be3a60a6586ba838e17786053da5f7fa0c57393f4a5ad7e16d50f",
    "ch39-shell-local-octahedral-chirality.py": "93424ecc90cf2f5666a1561594199771d76ccad1e83b37abc7d3560f3afc7244",
    "ch39-shell-berry-rh-matching.py": "ca73475bdb1321ef2f77b076c2138065b319576bf69027229b8f93aefab72e30",
    "ch39-shell-rh-arc-laplacian.py": "b6bddc6dbb9e16ce3e5b8d357ff5fb20363b516ec5fbe42f07446ac635a9b536",
    "ch39-shell-rh-parent-threshold.py": "6ad8a6ee9e874b1fad147d74ce97083edd178b2ffc96409c72ded23b16bd55bf",
}
SITES = range(6)
FAMILY = range(9)
LOC = [(3 * i + r, 3 * i + s) for i in SITES for r in range(3) for s in range(3)]


def adjoint(matrix):
    return matrix.conjugate().transpose()


def identity(n):
    return acb_mat([[int(i == j) for j in range(n)] for i in range(n)])


def sub(matrix, rows, cols):
    return acb_mat([[matrix[i, j] for j in cols] for i in rows])


def site_indices(sites):
    return [9 * site + j for site in sites for j in FAMILY]


def complement(sites):
    return [site for site in SITES if site not in sites]


def squared_frobenius(matrix):
    return sum(abs(matrix[i, j]) ** 2
               for i in range(matrix.nrows()) for j in range(matrix.ncols()))


def certify_positive(matrix):
    # Each exact matrix passed here is Hermitian. Apply Sylvester's criterion.
    for size in range(1, matrix.nrows() + 1):
        leading = range(size)
        determinant = sub(matrix, leading, leading).det()
        assert determinant.real > 0 and determinant.imag.contains(0), size


def verify_ordinate():
    zero = acb.zeta_zero(43)
    lo = arb("129.57870419995605098576803390617997360864095")
    hi = arb("129.57870419995605098576803390617997360864096")
    assert zero.real == arb(1) / 2 and lo < zero.imag < hi
    counts = [int(t.zeta_nzeros().unique_fmpz()) for t in (lo, hi)]
    assert counts == [42, 43], counts
    print("positive zero 43 | endpoint counts", counts)


def build_matrices(model):
    a, b = model["hops"]()
    c = -b
    a_powers = [identity(18), a, a**2, a**3, a**4]
    c_powers = [identity(18), c, c**2, c**3, c**4]
    linear = acb_mat([
        [6 * sum(a_powers[4 - k][r, u] * c_powers[k][v, s] for k in range(5))
         - 48 * sum(a_powers[2 - k][r, u] * c_powers[k][v, s] for k in range(3))
         for u, v in LOC] for r, s in LOC
    ])
    cubic = acb_mat([[6 * a[r, u] * c[v, s] for u, v in LOC] for r, s in LOC])
    yukawa = model["m"]["yuk"]
    left, right = yukawa["zero_basis"](1), yukawa["zero_basis"](-1)
    phases = model["phases"]
    readout = acb_mat([[phases[u // 3] * left[v, i] * right[u, j] for u, v in LOC]
                       for i in range(3) for j in range(3)])
    return a, b, linear, cubic, readout


def check_original_formulas(model, original, a, b, linear, cubic, readout):
    assert linear.overlaps(original["quadratic"](a, b, 6) - 12 * original["quadratic"](a, b, 4))
    support = (0, 2, 5)
    blocks = [acb_mat([[acb(2 * site + j - i, 3 * i + j - site) / 11
                       for j in range(3)] for i in range(3)])
              if site in support else acb_mat(3, 3) for site in SITES]
    big_x = model["diagonal"](blocks)
    x = acb_mat([[big_x[r, s]] for r, s in LOC])
    direct_readout = original["compressed_yukawa"](x)
    flat_direct = acb_mat([[direct_readout[r, s]] for r in range(3) for s in range(3)])
    assert (readout * x).overlaps(flat_direct)
    x_transposed = acb_mat([[big_x[s, r]] for r, s in LOC])
    assert not (readout * x_transposed).overlaps(flat_direct)

    d = model["full"](a, b, big_x)
    full_gradient = 6 * d**5 - 48 * d**3 - 17 * d
    big_cubic = big_x * adjoint(big_x) * big_x
    y = acb_mat([[big_cubic[r, s]] for r, s in LOC])
    empty = site_indices(complement(support))
    direct = acb_mat([[full_gradient[LOC[i][0], 18 + LOC[i][1]]] for i in empty])
    assert sub(linear * x + cubic * y, empty, [0]).overlaps(direct)
    print("original quadratic, transpose readout and direct empty-site gradient checked")


def certify_pairs(linear, cubic, readout):
    count = 0
    for support in combinations(SITES, 2):
        s, e = site_indices(support), site_indices(complement(support))
        z_e = sub(readout, FAMILY, e)
        gram = z_e * adjoint(z_e)
        certify_positive(gram)
        projection = identity(36) - adjoint(z_e) * gram.solve(z_e)
        q = projection * sub(linear, e, s)
        j = projection * sub(cubic, e, s)
        opposite = (support[0] ^ 1) == support[1]
        alpha, beta = (arb("16.6"), arb("14.5")) if opposite else (arb("14.5"), arb("13.5"))
        certify_positive(adjoint(q) * q - alpha**2 * identity(18))
        certify_positive(beta**2 * identity(18) - adjoint(j) * j)
        count += 1
    assert count == 15
    print("station pairs", count, "| positive leading minors 135, 270, 270")


def certify_triples(linear, cubic, readout):
    det_bounds, cubic_bounds, support_bounds = [], [], []
    for support in combinations(SITES, 3):
        s, e = site_indices(support), site_indices(complement(support))
        q = sub(linear, e, s)
        z_s, z_e = sub(readout, FAMILY, s), sub(readout, FAMILY, e)
        c = -adjoint(z_e)
        block = acb_mat([[q[i, j] for j in range(27)] + [c[i, j] for j in FAMILY]
                         for i in range(27)]
                        + [[z_s[i, j] for j in range(27)] + [0] * 9 for i in FAMILY])
        determinant = abs(block.det())
        assert determinant > 0, support
        det_bounds.append(determinant.lower())
        certify_positive(adjoint(block) * block - arb(SIGMA_FLOOR)**2 * identity(36))
        cubic_bounds.append(squared_frobenius(sub(cubic, e, s)).sqrt().upper())

        # Derivative of (x, lambda) with respect to z at z=0.
        derivative = block.solve(acb_mat([[0] * 9 for _ in range(27)]
                                        + [[int(i == j) for j in FAMILY] for i in FAMILY]))
        for site in range(3):
            site_derivative = sub(derivative, range(9 * site, 9 * site + 9), FAMILY)
            site_det = abs(site_derivative.det())
            assert site_det > 0, (support, site)
            support_bounds.append(site_det.lower())
            certify_positive(adjoint(site_derivative) * site_derivative
                             - arb(SITE_SIGMA_FLOOR)**2 * identity(9))

        if support == (0, 1, 2):
            # Along z=t vec(E_00), differentiate the full constraint-stationarity residual at zero.
            x_prime = sub(derivative, range(27), [0])
            lambda_prime = sub(derivative, range(27, 36), [0])
            residual = sub(linear, s, s) * x_prime - adjoint(z_s) * lambda_prime
            residual_norm = squared_frobenius(residual).sqrt()
            assert residual_norm > 1

            # Floating point supplies a candidate vector. A ball Rayleigh quotient proves the upper bound.
            midpoint = np.array([[complex(block[i, j]) for j in range(36)] for i in range(36)])
            _, _, right_adjoint = np.linalg.svd(midpoint)
            trial = acb_mat([[acb(float(v.real), float(v.imag))] for v in right_adjoint[-1].conjugate()])
            assert squared_frobenius(block * trial) < (arb(3868) / 10**7)**2 * squared_frobenius(trial)

        print("S", support, "| det modulus lower", determinant.lower().str(10), flush=True)

    assert len(det_bounds) == 20 and min(det_bounds) > arb("3.14e15")
    assert len(support_bounds) == 60 and min(support_bounds) > 36598
    print("minimum determinant modulus lower endpoint", min(det_bounds).str(12))
    print("complex Gram leading minors", 20 * 36, "| minimum sigma_min in (0.0003867, 0.0003868)")
    print("minimum site derivative determinant modulus lower endpoint", min(support_bounds).str(12))
    print("site derivative Gram leading minors", 60 * 9, "| common sigma_min >", SITE_SIGMA_FLOOR)
    print("full constrained residual derivative norm (mu=0, S=012, Z direction E00)", residual_norm.str(12))
    return max(cubic_bounds)


def certify_radius(cubic_upper):
    cubic_bound = 51
    assert cubic_upper < cubic_bound
    inverse_bound = 3000
    assert fmpq(1, inverse_bound) < SIGMA_FLOOR
    radius_x = fmpq(1, 2**16)
    radius_z = fmpq(1, 2**30)
    self_map = inverse_bound * (radius_z + cubic_bound * radius_x**3) / radius_x
    contraction = 3 * inverse_bound * cubic_bound * radius_x**2
    assert self_map < fmpq(1, 5) and contraction < fmpq(1, 1000)
    solution_gain = 3001
    assert inverse_bound / (1 - inverse_bound * cubic_bound * radius_x**2) < solution_gain
    error_gain = inverse_bound * cubic_bound * solution_gain**3 * radius_z**2
    assert error_gain < SITE_SIGMA_FLOOR
    print("maximum cubic Frobenius upper endpoint", cubic_upper.str(12), "| certified <", cubic_bound)
    print("radii: z", radius_z, "(x,lambda)", radius_x, "| self-map ratio", self_map,
          "| Lipschitz bound", contraction)
    print("linearization error divided by ||z|| at most", error_gain, "| smaller than site sigma bound")


def main():
    if not __debug__:
        raise SystemExit("Run without Python optimization to enable all certificate assertions.")
    folder = Path(__file__).resolve().parent
    for name, digest in SOURCE_HASHES.items():
        assert sha256((folder / name).read_bytes()).hexdigest() == digest, (REVISION, name)
    original = run_path(str(folder / "ch39-shell-gw-sextic-spectral-mode.py"))
    model = original["w"]
    ctx.prec = 288
    print("pinned revision", REVISION, "| python-flint", flint.__version__, "| bits", ctx.prec)
    verify_ordinate()
    a, b, linear, cubic, readout = build_matrices(model)
    check_original_formulas(model, original, a, b, linear, cubic, readout)
    certify_pairs(linear, cubic, readout)
    certify_radius(certify_triples(linear, cubic, readout))


if __name__ == "__main__":
    main()
