"""Integer cohomology replay for the heavy Dirac family over flat twists of T4."""

import json
from itertools import combinations
from math import factorial

# Exterior basis order e1,e2,e3,e4,h1,h2,h3,h4, with both periods set to one.
FIBER = (1, 2, 3, 4)
DUAL = (5, 6, 7, 8)
FIBER_VOLUME = {FIBER: 1}
DUAL_VOLUME = {DUAL: 1}
UNIT = {(): 1}
PLANES = tuple(combinations(FIBER, 2))
Z = {(1, 2): 1, (3, 4): 3}
POINCARE = {(i, j): -1 for i, j in zip(FIBER, DUAL)}


def linear_combination(*terms):
    result = {}
    for weight, form in terms:
        for blade, coefficient in form.items():
            result[blade] = result.get(blade, 0) + weight * coefficient
    return {blade: coefficient for blade, coefficient in result.items() if coefficient}


def wedge(left, right):
    result = {}
    for first, a in left.items():
        for second, b in right.items():
            if set(first).isdisjoint(second):
                sign = (-1) ** sum(i > j for i in first for j in second)
                blade = tuple(sorted(first + second))
                result[blade] = result.get(blade, 0) + sign * a * b
    return {blade: coefficient for blade, coefficient in result.items() if coefficient}


def integrate_fiber(form):
    return {
        blade[4:]: coefficient
        for blade, coefficient in form.items()
        if blade[:4] == FIBER
    }


def exponential_components(two_form):
    power = UNIT
    components = []
    for n in range(5):
        component = {}
        for blade, coefficient in power.items():
            quotient, remainder = divmod(coefficient, factorial(n))
            assert remainder == 0
            assert len(blade) == 2 * n
            component[blade] = quotient
        components.append(component)
        power = wedge(power, two_form)
    assert power == {}
    return components


def transform(form, kernel):
    return integrate_fiber(wedge(form, kernel))


def periods(form):
    return [form.get((i + 4, j + 4), 0) for i, j in PLANES]


def heavy_chern(positive_charges, opposite_left_charges, weak_c1):
    assert len(positive_charges) == len(opposite_left_charges)
    charge_sum = sum(positive_charges) + sum(opposite_left_charges)
    square_difference = (
        sum(x * x for x in positive_charges)
        - sum(y * y for y in opposite_left_charges)
    )
    # Multiply the flavor virtual character by the rank-two weak character.
    ch_one = linear_combination((2 * charge_sum, Z))
    ch_two = linear_combination(
        (charge_sum, wedge(weak_c1, Z)),
        (square_difference, wedge(Z, Z)),
    )
    return charge_sum, linear_combination((1, ch_one), (1, ch_two))


def verify_normalization():
    generators = [{(i,): 1} for i in FIBER + DUAL]
    for first in generators:
        assert wedge(first, first) == {}
    for first, second in combinations(generators, 2):
        assert wedge(first, second) == linear_combination((-1, wedge(second, first)))
    assert integrate_fiber(FIBER_VOLUME) == UNIT
    assert integrate_fiber(DUAL_VOLUME) == {}
    assert wedge(Z, Z) == {(1, 2, 3, 4): 6}

    components = exponential_components(POINCARE)
    for n, component in enumerate(components):
        # Moving the dual generators past the fiber generators costs n(n-1)/2 swaps.
        expected = {
            subset + tuple(i + 4 for i in subset): (-1) ** (n + n * (n - 1) // 2)
            for subset in combinations(FIBER, n)
        }
        assert component == expected
    kernel = linear_combination(*((1, form) for form in components))
    assert transform(UNIT, kernel) == DUAL_VOLUME
    assert transform(FIBER_VOLUME, kernel) == UNIT
    expected_dual = (
        {(7, 8): -1}, {(6, 8): 1}, {(6, 7): -1},
        {(5, 8): -1}, {(5, 7): 1}, {(5, 6): -1},
    )
    for plane, expected in zip(PLANES, expected_dual):
        assert transform({plane: 1}, kernel) == expected
    opposite = exponential_components(linear_combination((-1, POINCARE)))
    inverse_kernel = linear_combination(*((1, form) for form in opposite))
    assert wedge(kernel, inverse_kernel) == UNIT
    assert transform(Z, kernel) == transform(Z, inverse_kernel) == {
        (5, 6): -3, (7, 8): -1
    }
    return kernel


def main():
    kernel = verify_normalization()
    light_anomaly = 3 * (3 * 1 + 1)
    charge_sum, heavy = heavy_chern((-6,), (-6,), {})
    assert charge_sum == -light_anomaly == -12
    assert heavy == linear_combination((-24, Z))
    family = transform(heavy, kernel)
    assert family == {(5, 6): 72, (7, 8): 24}
    assert wedge(family, family) == {DUAL: 3456}
    determinant = linear_combination((-1, family))
    assert periods(determinant) == [-72, 0, 0, 0, 0, -24]
    assert all(a % 2 == 0 for a in determinant.values())
    single_component = {blade: a // 2 for blade, a in determinant.items()}
    assert periods(single_component) == [-36, 0, 0, 0, 0, -12]

    # Different charges or a different background may change the ordinary index.
    _, nonzero = heavy_chern((-9,), (-3,), {(1, 3): 1})
    other_charges = transform(nonzero, kernel)
    assert other_charges == {(): 432, **family}
    _, weak_flux = heavy_chern((-6,), (-6,), {(1, 2): 1})
    other_weak_flux = transform(weak_flux, kernel)
    assert other_weak_flux == {(): -36, **family}

    # Check mixed hypercharge blocks and the scope of an ungraded singlet sum.
    s3, block3 = heavy_chern((0, 3), (-6, -3), {(1, 3): 1})
    s9, block9 = heavy_chern((3, -3), (-3, -3), {(1, 3): 3})
    assert (s3, s9) == (-6, -6)
    block_sum = transform(linear_combination((1, block3), (1, block9)), kernel)
    assert block_sum == {(): -216, **family}
    # Two rank-one vectorlike singlet pairs with x=y=+6 have virtual ch=+24z.
    singlets = linear_combination((2 * (6 + 6), Z))
    with_singlets = transform(linear_combination((1, heavy), (1, singlets)), kernel)
    assert with_singlets == {}
    assert (3 * 1 + 1) % 3 == 1

    print(json.dumps({
        "coordinate_planes": ["".join(map(str, plane)) for plane in PLANES],
        "z_square": wedge(Z, Z)[FIBER],
        "poincare_top_coefficient": kernel[FIBER + DUAL],
        "transform_z_periods": periods(transform(Z, kernel)),
        "heavy_weak_anomaly_at_2T_eq_1": charge_sum,
        "example_ordinary_index": family.get((), 0),
        "example_other_charges_ordinary_index": other_charges[()],
        "example_nonorthogonal_weak_flux_ordinary_index": other_weak_flux[()],
        "example_two_blocks_ordinary_index": block_sum[()],
        "example_singlet_cancellation": not with_singlets,
        "family_ch1_periods": periods(family),
        "family_ch2_dual_degree_four": family.get(DUAL, 0),
        "family_c1_square": wedge(family, family)[DUAL],
        "family_c2_dual_degree_four": wedge(family, family)[DUAL] // 2,
        "operator_determinant_signed_periods_if_transverse": periods(determinant),
        "single_weak_component_signed_periods_if_transverse": periods(single_component),
        "operator_determinant_divisor_self_intersection": wedge(determinant, determinant)[DUAL],
        "qqql_residual_charge": (3 * 1 + 1) % 3,
    }, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
