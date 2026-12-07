"""Replay the spatial Ricci Ward identity and the unequal-mass TT resonance."""

from fractions import Fraction
from itertools import permutations, product


PERIOD = 4
AXES = range(3)
COMPONENTS = tuple(product(AXES, repeat=2))
VERTEX = (0, 0, 0)
HALF = Fraction(1, 2)
X, Y, Z = AXES


def component_parity(i, j):
    return tuple(int((axis == i) != (axis == j)) for axis in AXES)


def sample(parity, values):
    """Store field values at doubled coordinates on their periodic parity grid."""
    return {
        tuple(2 * index + offset for index, offset in zip(site, parity)): Fraction(values(site))
        for site in product(range(PERIOD), repeat=3)
    }


def shift(site, axis, offset):
    shifted = list(site)
    shifted[axis] = (shifted[axis] + offset) % (2 * PERIOD)
    return tuple(shifted)


def difference(field, axis, spacings):
    return {
        shift(site, axis, 1): (field[shift(site, axis, 2)] - value) / spacings[axis]
        for site, value in field.items()
    }


def combine(*terms):
    sites = terms[0][1].keys()
    assert all(field.keys() == sites for _, field in terms)
    return {site: sum(weight * field[site] for weight, field in terms) for site in sites}


def gauge_variation(vector, spacings):
    return {
        (i, j): combine((1, difference(vector[j], i, spacings)),
                        (1, difference(vector[i], j, spacings)))
        for i, j in COMPONENTS
    }


def divergence(tensor, spacings):
    return tuple(combine(*((1, difference(tensor[i, j], i, spacings)) for i in AXES))
                 for j in AXES)


def laplacian(field, spacings):
    return combine(*((1, difference(difference(field, i, spacings), i, spacings)) for i in AXES))


def trace(tensor):
    return combine(*((1, tensor[i, i]) for i in AXES))


def ricci(metric, spacings):
    div_metric = divergence(metric, spacings)
    trace_metric = trace(metric)
    return {
        (i, j): combine(
            (HALF, difference(div_metric[j], i, spacings)),
            (HALF, difference(div_metric[i], j, spacings)),
            (-HALF, laplacian(metric[i, j], spacings)),
            (-HALF, difference(difference(trace_metric, j, spacings), i, spacings)),
        )
        for i, j in COMPONENTS
    }


def adjoint_source(mixed, spacings):
    div_mixed = divergence(mixed, spacings)
    double_divergence = combine(*((1, difference(div_mixed[i], i, spacings)) for i in AXES))
    source = {}
    for i, j in COMPONENTS:
        terms = [
            (HALF, difference(div_mixed[j], i, spacings)),
            (HALF, difference(div_mixed[i], j, spacings)),
            (-HALF, laplacian(mixed[i, j], spacings)),
        ]
        if i == j:
            terms.append((-HALF, double_divergence))
        source[i, j] = combine(*terms)
    return source


def pair(first, second):
    assert first.keys() == second.keys()
    return sum(value * second[site] for site, value in first.items())


def tensor_pair(first, second):
    # The ordered index pairs count each off-diagonal entry twice.
    return sum(pair(first[i, j], second[i, j]) for i, j in COMPONENTS)


def transform_tensor(tensor, permutation, signs):
    return {
        (i, j): {
            tuple(signs[a] * site[permutation[a]] % (2 * PERIOD) for a in AXES):
            signs[i] * signs[j] * value
            for site, value in tensor[permutation[i], permutation[j]].items()
        }
        for i, j in COMPONENTS
    }


def symmetric_tensor(values):
    tensor = {}
    for i, j in COMPONENTS:
        if i <= j:
            tensor[i, j] = sample(component_parity(i, j), lambda site: values(i, j, site))
        else:
            tensor[i, j] = tensor[j, i]
    return tensor


def check_operator_identities(spacings):
    # The maps are linear and commute with whole-cell translations.
    # One impulse per independent component therefore suffices to span each input space.
    for component in AXES:
        gauge = tuple(sample(
            tuple(int(axis == i) for axis in AXES),
            lambda site: i == component and site == VERTEX,
        ) for i in AXES)
        response = ricci(gauge_variation(gauge, spacings), spacings)
        assert all(not any(field.values()) for field in response.values())

    for row, column in COMPONENTS:
        if row <= column:
            mixed = symmetric_tensor(lambda i, j, site: (i, j) == (row, column) and site == VERTEX)
            ward = divergence(adjoint_source(mixed, spacings), spacings)
            assert all(not any(field.values()) for field in ward)


def check_pointwise():
    spacings = tuple(map(Fraction, (4, 3, 3)))
    check_operator_identities(spacings)
    gauge = tuple(sample(
        tuple(int(axis == i) for axis in AXES),
        lambda site: Fraction((i + 1) * (site[0] * site[1] + site[2] ** 2)
                              + site[i] ** 2 - site[(i + 1) % 3], 5 + i),
    ) for i in AXES)
    metric = symmetric_tensor(lambda i, j, site: Fraction(
        (i + 1) * (site[0] ** 2 * site[1] + site[2]) + (j + 1) * site[1] * site[2], 3 + j))
    mixed = symmetric_tensor(lambda i, j, site: Fraction(
        (j + 2) * site[0] * site[2] ** 2 + (i + 1) * site[1] * site[2] + site[j] ** 2, 5 + i))
    variation = gauge_variation(gauge, spacings)
    assert all(any(field.values()) for field in variation.values())
    original = ricci(metric, spacings)
    changed = {ij: combine((1, metric[ij]), (1, variation[ij])) for ij in COMPONENTS}
    assert ricci(changed, spacings) == original

    source = adjoint_source(mixed, spacings)
    coupling = tensor_pair(mixed, original)
    assert coupling != 0
    assert tensor_pair(source, metric) == coupling
    assert tensor_pair(source, variation) == 0
    for i, ward in enumerate(divergence(source, spacings)):
        assert ward.keys() == gauge[i].keys()
        assert any(difference(source[i, i], i, spacings).values())
        assert not any(ward.values())

    symmetries = 0
    for permutation in permutations(AXES):
        if tuple(spacings[axis] for axis in permutation) != spacings:
            continue
        for signs in product((-1, 1), repeat=3):
            moved_metric = transform_tensor(metric, permutation, signs)
            moved_mixed = transform_tensor(mixed, permutation, signs)
            moved_ricci = ricci(moved_metric, spacings)
            moved_source = adjoint_source(moved_mixed, spacings)
            assert moved_ricci == transform_tensor(original, permutation, signs)
            assert moved_source == transform_tensor(source, permutation, signs)
            assert tensor_pair(moved_mixed, moved_ricci) == coupling
            symmetries += 1
    assert symmetries == 16
    print("Impulse and translation checks cover arbitrary period-four fields.")
    print("All 384 spatial Ricci samples are gauge invariant and all 192 Ward samples vanish.")
    print(f"Adjoint pairing = {coupling}. All {symmetries} spacing-preserving signed permutations agree.")


def phase_cosine(momentum, weights, mass_square):
    half_sine_squares = (0, HALF, 1, HALF)
    spatial = sum(weight * half_sine_squares[index % PERIOD] for index, weight in zip(momentum, weights))
    return 1 - 2 * (mass_square + spatial)


def point_split_numerator(left, right, i, j):
    """Evaluate the resonant component with the spacing factor 1/(a_i a_j) omitted."""
    quarter_turns = ((1, 0), (0, 1), (-1, 0), (0, -1))
    field = {}
    for site in sample(component_parity(i, j), lambda _: 0):
        total = sum((p + q) * position for p, q, position in zip(left, right, site))
        real, imaginary = 0, 0
        for first, second in product((-1, 1), repeat=2):
            exponent = total + first * (left[i] - right[i]) + second * (left[j] - right[j])
            # This fixture uses only even powers of the eighth root.
            assert exponent % 2 == 0
            cosine, sine = quarter_turns[(exponent // 2) % PERIOD]
            real -= first * second * cosine
            imaginary -= first * second * sine
        assert imaginary == 0
        field[site] = Fraction(real, 4)
    return field


def check_resonant_fixture():
    heavy, light, output = (0, 1, 0), (2, -1, 0), (2, 0, 0)
    assert tuple(p + q for p, q in zip(heavy, light)) == output
    weights = Fraction(1, 16), Fraction(1, 8), Fraction(1, 8)
    mass_heavy, mass_light = Fraction(105, 256), Fraction(7, 64)
    assert 0 < mass_light < mass_heavy
    assert mass_heavy + sum(weights) == Fraction(185, 256) < 1
    cosine_tt = phase_cosine(output, weights, 0)
    assert cosine_tt == Fraction(7, 8) > HALF
    # The TT angle is less than pi/3, so its second and third multiples
    # are determined uniquely by these cosines within (0, pi).
    assert phase_cosine(light, weights, mass_light) == 2 * cosine_tt**2 - 1 == Fraction(17, 32)
    assert phase_cosine(heavy, weights, mass_heavy) == 4 * cosine_tt**3 - 3 * cosine_tt == Fraction(7, 128)

    plane = sample(VERTEX, lambda site: (-1) ** site[X])
    plus = {ij: sample(component_parity(*ij), lambda _: 0) for ij in COMPONENTS}
    plus[Y, Y] = plane
    plus[Z, Z] = combine((-1, plane))

    # Physical a_y and a_z are sqrt(8). Their derivatives of this TT mode
    # have zero numerators, so use unit spacings when applying the stencil.
    spacings = Fraction(4), Fraction(1), Fraction(1)
    for axis in (Y, Z):
        assert all(not any(difference(field, axis, spacings).values()) for field in plus.values())
    assert not any(trace(plus).values())
    assert all(not any(field.values()) for field in divergence(plus, spacings))

    spatial_response = ricci(plus, spacings)
    for ij, field in plus.items():
        assert spatial_response[ij] == combine((Fraction(1, 8), field))

    yy = point_split_numerator(heavy, light, Y, Y)
    zz = point_split_numerator(heavy, light, Z, Z)
    yz = point_split_numerator(heavy, light, Y, Z)
    assert yy == point_split_numerator(light, heavy, Y, Y) == plane
    assert not any(zz.values())
    assert not any(yz.values())
    bare = (weights[Y] * pair(yy, plus[Y, Y]) + weights[Z] * pair(zz, plus[Z, Z])) / PERIOD**3
    spatial = (weights[Y] * pair(yy, spatial_response[Y, Y])
               + weights[Z] * pair(zz, spatial_response[Z, Z])) / PERIOD**3
    assert bare == Fraction(1, 8)
    assert spatial == Fraction(1, 64)
    assert spatial**2 / 2 == Fraction(1, 8192)

    # On the same massless TT mode with time step 1, the time second
    # difference has symbol -2(1-cos G). In spacetime Ricci it enters
    # with the opposite sign to the spatial Laplacian.
    time_second_symbol = -2 * (1 - cosine_tt)
    assert time_second_symbol == -Fraction(1, 4)
    for field in plus.values():
        wave_operator = combine((1, laplacian(field, spacings)), (-time_second_symbol, field))
        assert not any(wave_operator.values())
    print("Strict-CFL resonance: bare unit plus = 1/(8 sqrt(2)), spatial Ricci unit plus = 1/(64 sqrt(2)).")
    print("Spacetime Ricci unit plus = 0 on the same massless TT shell.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_pointwise()
    check_resonant_fixture()
