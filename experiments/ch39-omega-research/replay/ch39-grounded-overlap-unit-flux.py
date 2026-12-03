"""Certify the finite Wilson kernel of the grounded arithmetic overlap in unit flux."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
import os
from pathlib import Path
import sys

# Set these before importing either numerical library.
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from flint import acb, acb_mat, arb, ctx, fmpq, fmpq_mat

PIN = "c2391d0190a1906d4eb4cbf1a5e62872e6cff580"
INPUT = "ch39-grounded-free-overlap.json"
INPUT_SHA256 = "b703a7107dad9febf9e18024ee08ff63307c3d46a13b9642f54a40e73cb9c024"
ERROR = Fraction(1, 2**38)


def arithmetic_mass(path):
    payload = path.read_bytes()
    assert sha256(payload).hexdigest() == INPUT_SHA256
    shell = json.loads(payload)["shell"]
    sites = [tuple(site) for site in shell["grounded_site_order"]]
    rotation = [sites.index((y, z, x)) for x, y, z in sites]
    assert len(set(sites)) == 18 and (17, 17, 17) not in sites
    hits = shell["retained_ground_to_target_windows"]
    assert set(hits) == {"11", "17", "19"}
    vectors = [hits[level]["fixed_line_vector"] for level in sorted(hits)]
    norm2 = [sum(x*x for x in vector) for vector in vectors]
    assert norm2 == [6, 6, 90]
    for vector, level, norm in zip(vectors, sorted(hits), norm2):
        assert len(vector) == 18 and [vector[i] for i in rotation] == vector
        assert norm == hits[level]["fixed_line_vector_norm_squared"]
    assert all(sum(x*y for x, y in zip(u, v)) == 0 for u, v in combinations(vectors, 2))

    unit = fmpq_mat([[int(i == j) for j in range(18)] for i in range(18)])
    projector = sum(
        (fmpq_mat([[x*y for y in v] for x in v]) / norm for v, norm in zip(vectors, norm2)),
        fmpq_mat(18, 18),
    )
    mass = 2 * projector - unit
    plus = projector.rank()
    minus = (unit - projector).rank()
    assert projector == projector.transpose() == projector**2
    assert mass == mass.transpose() and mass**2 == unit
    assert (plus, minus) == (shell["wilson_mass_plus_rank"], shell["wilson_mass_minus_rank"])
    return {1: plus, -1: minus}


def spin_matrices():
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])
    gamma = [np.kron(x, sigma) for sigma in (x, y, z)] + [np.kron(y, np.eye(2))]
    unit = np.eye(4)
    gamma5 = gamma[0] @ gamma[1] @ gamma[2] @ gamma[3]
    for mu, g in enumerate(gamma):
        assert np.array_equal(g, g.conj().T) and np.array_equal(g @ g, unit)
        assert np.all(gamma5 @ g + g @ gamma5 == 0)
        assert all(np.all(g @ h + h @ g == 0) for h in gamma[:mu])
    assert np.array_equal(gamma5, gamma5.conj().T) and np.array_equal(gamma5 @ gamma5, unit)
    assert np.trace(gamma5) == 0
    return gamma, gamma5


def step(site, direction, displacement, side):
    target = list(site)
    target[direction] = (site[direction] + displacement) % side
    return tuple(target)


def link_power(site, direction, side):
    if direction % 2 == 0:
        return -site[direction + 1]
    return side * site[direction - 1] if site[direction] == side - 1 else 0


def exact_complex(z):
    real, imag = arb(float(z.real)), arb(float(z.imag))
    assert real.is_exact() and imag.is_exact()
    return acb(real, imag)


def magnetic_kernel(side):
    """Build H_m exactly in interval arithmetic with the spin index first."""
    volume = side**4
    sites = list(product(range(side), repeat=4))
    index = {site: i for i, site in enumerate(sites)}
    order = side**2
    roots = [acb(0, 2 * arb.pi() * k / order).exp() for k in range(order)]
    gamma, gamma5 = spin_matrices()
    gamma5_full = acb_mat(4 * volume, 4 * volume)
    hopping = acb_mat(4 * volume, 4 * volume)
    for i, site in enumerate(sites):
        for mu, nu in combinations(range(4), 2):
            exponent = (link_power(site, mu, side)
                        + link_power(step(site, mu, 1, side), nu, side)
                        - link_power(step(site, nu, 1, side), mu, side)
                        - link_power(site, nu, side))
            assert exponent % order == int((mu, nu) in ((0, 1), (2, 3)))

        for a, b in product(range(4), repeat=2):
            gamma5_full[a * volume + i, b * volume + i] = exact_complex(gamma5[a, b])

    for mu, g in enumerate(gamma):
        forward_spin = gamma5 @ (g - np.eye(4)) / 2
        backward_spin = forward_spin.conj().T
        for a, b in product(range(4), repeat=2):
            forward = exact_complex(forward_spin[a, b])
            backward = exact_complex(backward_spin[a, b])
            for i, site in enumerate(sites):
                neighbor = step(site, mu, 1, side)
                j = index[neighbor]
                phase = roots[link_power(site, mu, side) % order]
                row, col = a * volume + i, b * volume + j
                hopping[row, col] += forward * phase
                row, col = a * volume + j, b * volume + i
                hopping[row, col] += backward * phase.conjugate()
    return gamma5_full, {mass: (4 - mass) * gamma5_full + hopping for mass in (1, -1)}


def certify_row_norm(matrix, limit):
    bound = arb(fmpq(limit.numerator, limit.denominator))
    size = matrix.nrows()
    entries = iter(matrix.entries())
    for _ in range(size):
        row_sum = arb(0)
        for _ in range(size):
            value = next(entries)
            row_sum += abs(value.real) + abs(value.imag)
        assert row_sum < bound, f"Row bound failed: {row_sum}"


def validated_congruence(kernel):
    """Enclose the Gram and congruence defects of an eigensolver proposal."""
    size = kernel.nrows()
    proposal = np.array([[complex(float(z.real.mid()), float(z.imag.mid()))
                          for z in row] for row in kernel.tolist()])
    values, vectors = np.linalg.eigh(proposal)
    q = acb_mat(size, size, [exact_complex(z) for z in vectors.flat])
    q_star = q.conjugate().transpose()
    gram_defect = q_star * q
    residual = q_star * kernel * q
    for i, value in enumerate(values):
        guess = arb(float(value))
        assert guess.is_exact()
        gram_defect[i, i] -= 1
        residual[i, i] -= guess
    certify_row_norm(gram_defect, ERROR)
    certify_row_norm(residual, ERROR)

    diagonal = [Fraction(float(value)) for value in values]

    def inertia(shift, extra_error=0):
        defect = (1 + abs(shift)) * ERROR + (1 + ERROR) * extra_error
        assert all(abs(value - shift) > defect for value in diagonal)
        negative = sum(value < shift for value in diagonal)
        return {"positive": size - negative, "negative": negative, "zero": 0}

    return inertia, diagonal, q


def inertia_certificate(inertia, lower, upper):
    """Verify signs at zero and bound the smallest absolute eigenvalue."""
    negative_below = {str(t): inertia(t)["negative"] for t in (-upper, -lower, 0, lower, upper)}
    assert negative_below[str(-lower)] == negative_below[str(lower)]
    assert negative_below[str(-upper)] < negative_below[str(upper)]
    result = inertia(Fraction(0))
    return {
        "inertia": result,
        "index_nplus_minus_nminus": (result["negative"] - result["positive"]) // 2,
        "minimum_absolute_H_eigenvalue_open_interval": [str(lower), str(upper)],
        "negative_inertia_of_H_minus_t": negative_below,
    }


def overlap_zero_mode_bound(gamma5, diagonal, q):
    # For the unit-flux positive-mass block the polar/resolvent estimate
    # in the proof bounds ||sgn(H) - Q sgn(diag(d)) Q*|| by 210 ERROR.
    assert all(Fraction(1, 4) < abs(value) < 10 for value in diagonal)
    signed_columns = acb_mat(q.nrows(), q.ncols(), [
        z if diagonal[i % q.ncols()] > 0 else -z
        for i, z in enumerate(q.entries())
    ])
    approximation = gamma5 + signed_columns * q.conjugate().transpose()
    inertia, _, _ = validated_congruence(approximation)
    below = [inertia(Fraction(t), 210 * ERROR)["negative"] for t in (-1, 1)]
    assert below[1] - below[0] == 1
    return {"negative_inertia_of_gamma5D_minus_t": dict(zip(("-1", "1"), below)),
            "nonzero_overlap_singular_values_strictly_above": 1}


def background(side, ranks, endpoints):
    gamma5, kernels = magnetic_kernel(side)
    blocks = {}
    for mass, kernel in kernels.items():
        inertia, diagonal, q = validated_congruence(kernel)
        block = {
            "shell_multiplicity": ranks[mass],
            **inertia_certificate(inertia, *(Fraction(x) for x in endpoints[mass])),
        }
        if side == 3 and mass == 1:
            assert Fraction(endpoints[mass][0]) > Fraction(1, 4)
            assert block["index_nplus_minus_nminus"] == -1
            block["overlap"] = {
                **overlap_zero_mode_bound(gamma5, diagonal, q),
                "zero_modes": {"positive_chirality": 0, "negative_chirality": 1},
            }
        blocks[str(mass)] = block
    total_inertia = {
        sign: sum(b["shell_multiplicity"] * b["inertia"][sign] for b in blocks.values())
        for sign in ("positive", "negative", "zero")
    }
    index = sum(b["shell_multiplicity"] * b["index_nplus_minus_nminus"] for b in blocks.values())
    size = sum(total_inertia.values())
    gap = blocks["1"]["minimum_absolute_H_eigenvalue_open_interval"]
    assert Fraction(gap[1]) < Fraction(blocks["-1"]["minimum_absolute_H_eigenvalue_open_interval"][0])
    result = {
        "periodic_side": side,
        "flux_k12_k34": [1, 1],
        "plaquette_angle_over_2pi": str(Fraction(1, side**2)),
        "external_c1_square_over_2": 1,
        "blocks": blocks,
        "full_complex_dimension": size,
        "full_H_inertia": total_inertia,
        "full_minimum_absolute_H_eigenvalue_open_interval": gap,
        "full_index_nplus_minus_nminus": index,
        "trace_gamma5hat": 2 * index,
        "normalized_trace_gamma5hat": str(Fraction(2 * index, size)),
        "index_per_complex_dimension": str(Fraction(index, size)),
        "index_per_site": str(Fraction(index, side**4)),
    }
    if side == 3:
        # The negative mass sector has Re(A) >= I, hence no zero modes
        # and all overlap singular values exceed sqrt(2).
        result["overlap_zero_modes"] = {"positive_chirality": 0, "negative_chirality": ranks[1]}
        result["nonzero_overlap_singular_values_strictly_above"] = 1
    return result


def neutral_vacuum(ranks):
    # Exact Fourier quadratics for L=3. Signs of sine are immaterial here.
    xs = [0, Fraction(3, 2), Fraction(3, 2)]
    sine2 = [0, Fraction(3, 4), Fraction(3, 4)]
    nullity = {1: 0, -1: 0}
    for mass in ranks:
        gaps_squared = []
        for p in product(range(3), repeat=4):
            coords = [xs[k] for k in p]
            w = sum(coords)
            s2 = sum(sine2[k] for k in p)
            gap2 = (w - mass)**2 + s2
            expected = 1 + 2 * sum(a*b for a, b in combinations(coords, 2))
            assert gap2 == expected + (4*w if mass == -1 else 0)
            gaps_squared.append(gap2)
            if s2 == 0 and w < mass:
                nullity[mass] += 2 * ranks[mass]
        assert min(gaps_squared) == 1
    assert nullity == {1: 6, -1: 0}
    return {
        "periodic_side": 3,
        "flux_k12_k34": [0, 0],
        "full_H_inertia": {"positive": 2*3**4*sum(ranks.values()),
                           "negative": 2*3**4*sum(ranks.values()), "zero": 0},
        "full_minimum_absolute_H_eigenvalue": 1,
        "full_index_nplus_minus_nminus": 0,
        "overlap_zero_modes": {"positive_chirality": sum(nullity.values()),
                               "negative_chirality": sum(nullity.values())},
    }


def main():
    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit("Usage: python3 ch39-grounded-overlap-unit-flux.py [pinned JSON]; enable assertions")
    ctx.prec = 96
    ctx.threads = 1
    source = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).with_name(INPUT)
    ranks = arithmetic_mass(source)
    full = background(3, ranks, {1: ("0.3455097810", "0.3455097812"),
                                 -1: ("1.6428631757", "1.6428631760")})
    coarse = background(2, ranks, {1: ("0.1715728751", "0.1715728754"),
                                   -1: ("2.1715728751", "2.1715728754")})
    assert [full["blocks"][mass]["index_nplus_minus_nminus"] for mass in ("1", "-1")] == [-1, 0]
    assert full["full_index_nplus_minus_nminus"] == -3
    assert all(block["index_nplus_minus_nminus"] == 0 for block in coarse["blocks"].values())
    print(json.dumps({
        "projection_source": {"commit": PIN, "file": INPUT, "sha256": INPUT_SHA256},
        "wilson_r": 1,
        "lattice_spacing": 1,
        "wilson_mass": "2P-I",
        "spin_chirality": "gamma1 gamma2 gamma3 gamma4",
        "overlap_normalization": "D=I+gamma5*sign(H); index=-Tr(sign(H))/2",
        "congruence_row_norm_strict_upper_bound": str(ERROR),
        "unit_flux": full,
        "neutral_vacuum": neutral_vacuum(ranks),
        "coarse_unit_flux_control": coarse,
    }, indent=2))


if __name__ == "__main__":
    main()
