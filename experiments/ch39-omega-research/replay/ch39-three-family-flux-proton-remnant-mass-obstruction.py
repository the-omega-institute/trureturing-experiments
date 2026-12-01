"""Exact replay for the common-flavor T4 intersection and mass obstructions."""

from itertools import combinations, permutations
import json
from math import gcd


PLANES = tuple(combinations(range(1, 5), 2))
HYPERPLANE_DEGREES = (3, 9)


def form(**periods):
    """Coefficients in the oriented coordinate two-torus basis."""
    return tuple(periods.get(f"e{i}{j}", 0) for i, j in PLANES)


def linear_combination(*terms):
    return tuple(sum(weight * periods[index] for weight, periods in terms)
                 for index in range(len(PLANES)))


def cup(left, right):
    """Coefficient of e1 e2 e3 e4 by exterior multiplication."""
    total = 0
    for first, a in zip(PLANES, left):
        for second, b in zip(PLANES, right):
            if set(first).isdisjoint(second):
                inversions = sum(i > j for i, j in combinations(first + second, 2))
                total += (-1)**inversions * a * b
    return total


def pair_with_flux(z, weights):
    return cup(linear_combination((weights[0], z)), linear_combination((weights[1], z)))


def verify_torus():
    # Full parallel color and EM, with the optional parallel neutral Higgs r=2λ.
    lam = form(e13=1)
    r = linear_combination((2, lam))
    z = form(e12=1, e34=3)
    assert cup(z, z) == 6
    assert all(cup(left, right) == 0 for left in (lam, r) for right in (lam, r, z))
    class_terms = (
        ((1, r), (1, z)),
        ((1, lam), (-1, r), (1, z)),
        ((-2, lam), (1, r), (1, z)),
        ((-1, lam), (-1, r), (1, z)),
        ((-2, lam), (-1, z)),
        ((1, lam), (-1, z)),
        ((3, lam), (-1, z)),
    )
    weight_classes = [linear_combination(*terms) for terms in class_terms]
    squares = [cup(weight_class, weight_class) for weight_class in weight_classes]
    assert squares == [6] * 7
    # If the three singlet indices agree, equality gives 3n+3k=0 and 8n-2k=0.
    # Independently check the coefficient determinant and recover t from all three rows.
    singlet_coefficients = ((4, 2, 1), (1, -1, 1), (9, -3, 1))
    up, down, electron = singlet_coefficients
    constraint_a = (up[0] - down[0], up[1] - down[1])
    constraint_b = (electron[0] - down[0], electron[1] - down[1])
    determinant = constraint_a[0] * constraint_b[1] - constraint_a[1] * constraint_b[0]
    assert determinant == -30
    assert all(sum(coefficient * value for coefficient, value in zip(row, (0, 0, 3))) == 3
               for row in singlet_coefficients)
    # PD(z)=T34+3T12, with the two oriented coordinate subtori intersecting at +1.
    pd_z_12_34 = (3, 1)
    assert cup(z, z) == 2 * pd_z_12_34[0] * pd_z_12_34[1]
    return z, {
        "coordinate_two_torus_order": [f"{i}{j}" for i, j in PLANES],
        "flux_z_periods": z,
        "PD_z_coefficients_T12_T34": pd_z_12_34,
        "seven_weight_indices": [square // 2 for square in squares],
        "singlet_difference_determinant": determinant,
        "z_square": cup(z, z),
    }


def verify_scalars(z):
    joint = pair_with_flux(z, (3, 12))
    assert joint == 216 and pair_with_flux(z, (3, 3)) == 54
    assert pair_with_flux(z, (3, -12)) == -216
    assert gcd(3, 3, 12) == 3 and gcd(12, 12) == 12

    # On X1=0 the four factors X2+j² X0 give four distinct affine regular values.
    affine_targets = []
    for j in range(1, 5):
        target = (0, -j**2)
        for u, v in ((j, -j), (-j, j)):
            assert (u + v, u * v) == target
            assert (u - v)**2 == 4 * j**2  # positive real Jacobian of multiplication
        assert [k for k in range(1, 5) if target[1] + k**2 == 0] == [j]
        affine_targets.append(target)
    first_degree, second_degree = HYPERPLANE_DEGREES
    pullback_hyperplane = form(e12=first_degree, e34=second_degree)
    assert pullback_hyperplane == linear_combination((3, z))
    cp2_degree = cup(pullback_hyperplane, pullback_hyperplane)
    assert cp2_degree == 2 * first_degree * second_degree == 54
    assert len(affine_targets) * cp2_degree == joint
    return {
        "S3_S12_intersection": joint,
        "S3_S3_intersection": pair_with_flux(z, (3, 3)),
        "CP1_map_degrees": HYPERPLANE_DEGREES,
        "CP2_witness_degree": cp2_degree,
        "CP2_regular_joint_targets": affine_targets,
        "positive_transverse_joint_zeros_in_witness": len(affine_targets) * cp2_degree,
    }


def determinant_weight(positive_charges, negative_charges):
    """Check the charge of every formal determinant term for the example blocks."""
    assert len(positive_charges) == len(negative_charges) > 0
    determinant_weights = {
        -sum(x + y for x, y in zip(positive_charges, pairing))
        for pairing in permutations(negative_charges)
    }
    assert determinant_weights == {-sum(positive_charges) - sum(negative_charges)}
    return determinant_weights.pop()


def verify_masses(z):
    # For dimension two, trivial action of the kernel on a color singlet requires q+3=0 mod 6.
    assert [q for q in range(6) if (q + 3) % 6 == 0] == [3]
    light_weak = 3 * (3 * 1 + 1)
    assert light_weak == 12
    original_weight = determinant_weight((-6,), (-6,))
    blocks = ((3, (0, 3), (-6, -3)), (9, (3, -3), (-3, -3)))
    block_weights = []
    for q, plus, minus in blocks:
        positive_sm_det = 1 + 2 * ((q - 3) // 6)
        negative_sm_det = -positive_sm_det
        assert positive_sm_det == q // 3
        assert len(plus) * positive_sm_det + len(minus) * negative_sm_det == 0
        block_weights.append(determinant_weight(plus, minus))
    assert block_weights == [6, 6]
    net_weight = sum(block_weights)
    assert net_weight == original_weight == light_weak
    defects = [pair_with_flux(z, (net_weight, charge)) for charge in (1, 3, 12)]
    assert defects == [72, 216, 864]
    qqql_charge = 3 * 1 + 1
    assert qqql_charge % 3 == 1
    return {
        "light_SU2_squared_X_at_2T_eq_1": light_weak,
        "required_heavy_SU2_squared_X_at_2T_eq_1": -light_weak,
        "example_two_doublet_block_determinant_weights": block_weights,
        "net_flavor_determinant_weight": net_weight,
        "net_flavor_determinant_c1_periods": linear_combination((net_weight, z)),
        "net_PD_pairings_with_z_S3_S12": defects,
        "QQQL_mod_3": qqql_charge % 3,
    }


def main():
    z, torus = verify_torus()
    result = {"torus": torus, "scalars": verify_scalars(z), "masses": verify_masses(z)}
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
