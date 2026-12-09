from itertools import product

from sympy import I, Matrix, Rational, expand, eye, kronecker_product, simplify, sqrt


pauli_x = Matrix([[0, 1], [1, 0]])
pauli_y = Matrix([[0, -I], [I, 0]])
pauli_z = Matrix([[1, 0], [0, -1]])
rotors = [eye(2), -I * pauli_x, -I * pauli_y, -I * pauli_z]
rotors += [(eye(2) - I * (sx * pauli_x + sy * pauli_y + sz * pauli_z)) / 2
           for sx, sy, sz in product((-1, 1), repeat=3)]
actions = [kronecker_product(left, right.conjugate())
           for left, right in product(rotors, repeat=2)]

vectors = [(Matrix([1, 0, 0, 0]), Rational(1)),
           (Matrix([1, 0, 0, 1]) / sqrt(2), Rational(0)),
           (Matrix([Rational(3, 5), 0, 0, I * Rational(4, 5)]), Rational(49, 625))]
for source, source_bloch in vectors:
    orbit = [action * source for action in actions]
    for analyzer, analyzer_bloch in vectors:
        amplitudes = [(analyzer.H * output)[0] for output in orbit]
        probabilities = [expand(a * a.conjugate()) for a in amplitudes]
        assert sum(probabilities) / len(actions) == Rational(1, 4)
        variance = sum((p - Rational(1, 4))**2 for p in probabilities) / len(actions)
        expected = (9 - 6 * analyzer_bloch - 6 * source_bloch
                    + 10 * analyzer_bloch * source_bloch) / 144
        assert variance == expected

root = sqrt(2) / 3


def majorant(value):
    return root + (value - root**2) / (2 * root) - (
        (value - root**2)**2 / (2 * root * (1 + root)**2))


finite_law = [(Rational(2, 9), Rational(27, 28)), (1, Rational(1, 28))]
assert sum(x * weight for x, weight in finite_law) == Rational(1, 4)
assert sum(x**2 * weight for x, weight in finite_law) == Rational(1, 12)
assert all(simplify(majorant(x) - sqrt(x)) == 0 for x, _ in finite_law)
bound = sum(sqrt(x) * weight for x, weight in finite_law)
assert simplify(bound - (1 + 9 * sqrt(2)) / 28) == 0
assert simplify(1 - bound**2 - (621 - 18 * sqrt(2)) / 784) == 0

print('PASS. Nine exact 144-label moment comparisons and the analytic envelope bound.')

outcomes = list(product((-1, 1), repeat=2))
for count in (2, 3):
    effects = []
    for a, b in outcomes:
        signed_axes = a * pauli_x + b * pauli_z
        if count == 3:
            signed_axes += a * b * pauli_y
        effect = (eye(2) + signed_axes / sqrt(count)) / 4
        assert (effect * effect - effect / 2).applyfunc(simplify).is_zero_matrix
        effects.append(effect)
    assert (sum(effects, 0 * eye(2)) - eye(2)).applyfunc(simplify).is_zero_matrix
    signs = [[a for a, b in outcomes], [b for a, b in outcomes], [a * b for a, b in outcomes]]
    for target, pattern in list(zip((pauli_x, pauli_z, pauli_y), signs))[:count]:
        compression = sum((sign * effect for sign, effect in zip(pattern, effects)), 0 * eye(2))
        squared_error = 2 * eye(2) - compression * target - target * compression
        expected = (2 - 2 / sqrt(count)) * eye(2)
        assert (squared_error - expected).applyfunc(simplify).is_zero_matrix

print('PASS. Exact dilations attain both Klein-four joint-return bounds.')

identity = eye(2)
paulis = dict(zip('IXYZ', (identity, pauli_x, pauli_y, pauli_z)))
words = {
    'XI': (11, 273), 'IX': (13, 30), 'XX': (13, 3),
    'IY': (11, 2310), 'YI': (13, 385), 'YY': (13, 455),
    'XY': (13, 273), 'YX': (11, 715), 'ZZ': (11, 2),
}
square = {label: kronecker_product(*(paulis[axis] for axis in label)) for label in words}
rows = (('XI', 'IX', 'XX'), ('IY', 'YI', 'YY'), ('XY', 'YX', 'ZZ'))
columns = tuple(zip(*rows))
for context, sign in zip(rows + columns, (1, 1, 1, 1, 1, -1)):
    a, b, c = (square[label] for label in context)
    assert a * b == b * a and a * c == c * a and b * c == c * b
    assert a * b * c == sign * eye(4)
    for a_sign, b_sign in outcomes:
        effect = (eye(4) + a_sign * a) * (eye(4) + b_sign * b) / 4
        assert effect.H == effect and effect * effect == effect
        assert c * effect == sign * a_sign * b_sign * effect
assert not any(all(signs[context[0]] * signs[context[1]] * signs[context[2]] == required
                   for context, required in zip(rows + columns, (1, 1, 1, 1, 1, -1)))
               for signs in (dict(zip(words, pattern)) for pattern in product((-1, 1), repeat=9)))

local_reference = (identity + (pauli_x + pauli_y + pauli_z) / sqrt(3)) / 2
assert (local_reference**2 - local_reference).applyfunc(simplify).is_zero_matrix
reference = kronecker_product(local_reference, local_reference)
squared_overlaps = []
grid_overlaps = []
root = (1 + I * sqrt(3)) / 2
phase_grid = [expand(root**index) for index in range(6)]
for action in actions:
    amplitude = (reference * action).trace()
    squared_overlaps.append(simplify(amplitude * amplitude.conjugate()))
    grid_overlaps.append(max(simplify((phase.conjugate() * amplitude).as_real_imag()[0])
                             for phase in phase_grid))
assert set(squared_overlaps) == {Rational(1), Rational(1, 3), Rational(1, 9)}
assert set(grid_overlaps) == {Rational(1), Rational(1, 2), Rational(1, 3)}

for label, word in words.items():
    left_total, right_total = identity, identity
    lift = identity
    for address in word:
        signs = [1 if address % prime == 0 else -1 for prime in (2, 3, 5, 7, 11, 13)]
        left = (identity - I * (signs[0] * pauli_x + signs[1] * pauli_y + signs[2] * pauli_z)) / 2
        right = (identity - I * (signs[3] * pauli_x + signs[4] * pauli_y + signs[5] * pauli_z)) / 2
        next_lift = left * lift * right.H
        assert simplify((lift.H * next_lift).trace() / 2) == Rational(1, 2)
        lift = next_lift
        left_total, right_total = left * left_total, right * right_total
    action = kronecker_product(left_total, right_total.conjugate())
    phase = simplify((square[label].H * action).trace() / 4)
    assert phase in (-1, 1, -I, I)
    assert (action - phase * square[label]).applyfunc(simplify).is_zero_matrix

print('PASS. Exact contextuality square, all 144 optimum overlaps and nine strict two-address witnesses.')


def quaternion_product(left, right):
    w, x, y, z = left
    s, u, v, t = right
    doubled = (w*s - x*u - y*v - z*t, w*u + x*s + y*t - z*v,
               w*v - x*t + y*s + z*u, w*t + x*v - y*u + z*s)
    assert all(coefficient % 2 == 0 for coefficient in doubled)
    return tuple(coefficient // 2 for coefficient in doubled)


def signed_representative(pair):
    return min(pair, tuple(tuple(-value for value in quaternion) for quaternion in pair))


trigrams = list(product((-1, 1), repeat=3))
guarded_at_one = [(left, right) for left, right in product(trigrams, repeat=2)
                  if sum(a != b for a, b in zip(left, right)) == 1]
oriented_axes = list(product(range(3), (-1, 1)))
double_one = (2, 0, 0, 0)
for (i, i_sign), (j, j_sign) in product(oriented_axes, repeat=2):
    admitted = [((1, *left), (1, *right)) for left, right in guarded_at_one
                if i_sign * left[i] == j_sign * right[j]]
    expected = 12 if i != j else (16 if i_sign == j_sign else 8)
    assert len(admitted) == expected
    identity_pair = signed_representative((double_one, double_one))
    layer = {identity_pair}
    signed_counts = [1]
    projective_counts = [1]
    for _ in range(4):
        layer = {signed_representative((quaternion_product(left, move_left),
                                       quaternion_product(right, move_right)))
                 for (left, right), (move_left, move_right) in product(layer, admitted)}
        signed_counts.append(len(layer))
        projective_counts.append(len({tuple(min(unit, tuple(-v for v in unit)) for unit in pair)
                                      for pair in layer}))
    assert signed_counts == {8: [1, 8, 45, 92, 96], 12: [1, 12, 59, 94, 96],
                             16: [1, 16, 70, 94, 96]}[expected]
    assert projective_counts == {8: [1, 8, 39, 48, 48], 12: [1, 12, 44, 48, 48],
                                 16: [1, 16, 44, 48, 48]}[expected]

print('PASS. All 36 oriented axial pairs cover 48 projective classes at length three and 96 signed endpoints at length four.')


def spin_matrix(unit):
    return (unit[0] * identity - I * (unit[1] * pauli_x + unit[2] * pauli_y + unit[3] * pauli_z)) / 2


raw = [4, 1 + I * sqrt(3), 2 * (1 + I * sqrt(3)), 3 - I * sqrt(3)]
assert simplify(sum(value.conjugate() * value for value in map(expand, raw))) == 48
coefficient = raw[0] * identity - I * (raw[1] * pauli_x + raw[2] * pauli_y + raw[3] * pauli_z)
assert expand(coefficient.det()) == 12 + 4 * I * sqrt(3)
state = Matrix([coefficient[i, j] / sqrt(96) for i, j in product(range(2), repeat=2)])


def auxiliary_overlap(pair):
    left, right = (spin_matrix(unit) for unit in pair)
    return simplify((state.H * kronecker_product(left, right.conjugate()) * state)[0])


def guarded_layers(overlap, length):
    admitted = {}
    for left, right in guarded_at_one:
        address = 1
        for prime, sign in zip((2, 3, 5, 7, 11, 13), left + right):
            if sign > 0:
                address *= prime
        pair = ((1, *left), (1, *right))
        if overlap(pair) == Rational(1, 2):
            admitted[address] = pair

    layer = {signed_representative((double_one, double_one))}
    signed_counts = [1]
    projective_counts = [1]
    for _ in range(length):
        layer = {signed_representative((quaternion_product(left, move_left),
                                       quaternion_product(right, move_right)))
                 for (left, right), (move_left, move_right) in product(layer, admitted.values())}
        signed_counts.append(len(layer))
        projective_counts.append(len({tuple(min(unit, tuple(-v for v in unit)) for unit in pair)
                                      for pair in layer}))
    return set(admitted), signed_counts, projective_counts, layer


first_letters, signed_counts, projective_counts, layer = guarded_layers(auxiliary_overlap, 4)
assert first_letters == {2, 5, 42, 715, 6006, 15015}
assert signed_counts == [1, 6, 29, 78, 96]
assert projective_counts == [1, 6, 25, 48, 48]

grid_scores = []
for pair in sorted(layer):
    amplitude = auxiliary_overlap(pair)
    real, imaginary = (abs(part) for part in amplitude.as_real_imag())
    grid_scores.append(max(real, simplify((real + sqrt(3) * imaginary) / 2)))
assert min(grid_scores) == Rational(1, 6)

print('PASS. The pure entangled witness covers all 48 classes with minimum six-phase real overlap 1/6.')

overlap_floor = Rational(1797, 10000)
local_magnitude = 2 * overlap_floor / sqrt(3)
b = Rational(4127, 20000)
d = Rational(3303, 10000)
c = 1 - overlap_floor - d
left_bloch = local_magnitude * Matrix([1, -1, -1])
right_bloch = local_magnitude * Matrix([-1, -1, -1])
correlation = Matrix([[-overlap_floor, -b, -c], [4 * overlap_floor, b, -d],
                      [overlap_floor, -2 * overlap_floor, overlap_floor]])
pauli_axes = (pauli_x, pauli_y, pauli_z)
density = eye(4)
for i, axis in enumerate(pauli_axes):
    density += (left_bloch[i] * kronecker_product(axis, identity)
                + right_bloch[i] * kronecker_product(identity, axis.conjugate()))
for i, j in product(range(3), repeat=2):
    density += correlation[i, j] * kronecker_product(pauli_axes[i], pauli_axes[j].conjugate())
density /= 4
assert density.H == density and density.trace() == 1
principal_minors = [simplify(density[:n, :n].det()) for n in range(1, 5)]
assert principal_minors == [
    (11797 - 2396 * sqrt(3)) / 40000,
    (36006761 - 11980000 * sqrt(3)) / 800000000,
    (187635282431 - 60300872364 * sqrt(3)) / 128000000000000,
    Rational(578192884377, 10240000000000000000)]
assert all(minor > 0 for minor in principal_minors)
partial_transpose = Matrix(4, 4, lambda i, j: density[2*(i//2) + j%2, 2*(j//2) + i%2])
assert simplify(partial_transpose.det()) == -Rational(110344451466854247, 10240000000000000000)


def mixed_overlap(pair):
    left, right = pair
    l = Matrix(left[1:])
    r = Matrix(right[1:])
    return (left[0]*right[0] + (l.T * correlation * r)[0]
            + I * (left[0]*r.dot(right_bloch) - right[0]*l.dot(left_bloch))) / 4


first_letters, signed_counts, projective_counts, layer = guarded_layers(mixed_overlap, 5)
assert first_letters == {13, 42, 66, 455, 715, 2310}
assert signed_counts[5] == 96 and all(count < 96 for count in signed_counts[:5])
assert projective_counts[3] == 48 and all(count < 48 for count in projective_counts[:3])
grid_scores = []
for pair in sorted(layer):
    left, right = (spin_matrix(unit) for unit in pair)
    amplitude = mixed_overlap(pair)
    assert expand((density * kronecker_product(left, right.conjugate())).trace() - amplitude) == 0
    real, imaginary = (abs(part) for part in amplitude.as_real_imag())
    grid_scores.append(max(real, (real + sqrt(3) * imaginary) / 2))
assert min(grid_scores) == overlap_floor

print('PASS. The entangled density over Q(sqrt(3)) covers all 48 classes with minimum six-phase real overlap 1797/10000.')

# Use the standard (unconjugated on the right) Hermitian Pauli basis.
standard_axes = (identity, *pauli_axes)
standard_labels = list(product(range(4), repeat=2))[1:]
pauli_values = Matrix([-1187, -3561, 1187, -1187, 1033, 1828, 1269, 1187,
                      1270, -1827, 1032, 1187, -1108, -1345, 1108]) / 5000
strong_density = (eye(4) + sum((coefficient * kronecker_product(standard_axes[a], standard_axes[b])
                              for coefficient, (a, b) in zip(pauli_values, standard_labels)),
                             0 * eye(4))) / 4
assert strong_density.H == strong_density and strong_density.trace() == 1
strong_minors = [strong_density[:n, :n].det() for n in range(1, 5)]
assert strong_minors == [Rational(4241, 10000), Rational(3676083, 400000000),
                         Rational(2487400469, 2000000000000),
                         Rational(220632953, 5000000000000000)]
assert all(value > 0 for value in strong_minors)
strong_partial_transpose = Matrix(4, 4, lambda i, j: strong_density[2*(i//2) + j%2, 2*(j//2) + i%2])
assert strong_partial_transpose.det() < 0


def standard_overlap(pair, density=strong_density):
    left, right = (spin_matrix(unit) for unit in pair)
    return expand((density * kronecker_product(left, right.conjugate())).trace())


first_letters, signed_counts, projective_counts, layer = guarded_layers(standard_overlap, 6)
assert {2, 182, 130} <= first_letters
assert 48 in projective_counts and 96 in signed_counts
grid_scores = []
for pair in sorted(layer):
    real, imaginary = (abs(part) for part in standard_overlap(pair).as_real_imag())
    grid_scores.append(max(real, (real + sqrt(3) * imaginary) / 2))
assert min(grid_scores) == 1187 * sqrt(3) / 10000

print('PASS. The rational Pauli density covers all 48 classes with minimum six-phase real overlap 1187 sqrt(3)/10000.')
print('First letters:', sorted(first_letters), 'signed counts:', signed_counts, 'projective counts:', projective_counts)

sharper_values = Matrix([-237802, -713406, 237802, -237802, 205944, 365951, 251879, 237802,
                         251880, -365950, 205943, 237802, -222163, -268099, 222163]) / 10**6
sharper_density = (eye(4) + sum((value * kronecker_product(standard_axes[a], standard_axes[b])
                               for value, (a, b) in zip(sharper_values, standard_labels)), 0 * eye(4))) / 4
assert sharper_density.H == sharper_density and sharper_density.trace() == 1
assert all(sharper_density[:n, :n].det() > 0 for n in range(1, 5))
partial_transpose = Matrix(4, 4, lambda i, j: sharper_density[2*(i//2) + j%2, 2*(j//2) + i%2])
assert partial_transpose.det() < 0

first_letters, signed_counts, projective_counts, layer = guarded_layers(
    lambda pair: standard_overlap(pair, sharper_density), 5)
assert first_letters == {2, 130, 165, 182, 231, 15015}
assert signed_counts == [1, 6, 27, 68, 93, 96]
assert projective_counts == [1, 6, 25, 48, 48, 48]
grid_scores = []
for pair in sorted(layer):
    real, imaginary = (abs(part) for part in standard_overlap(pair, sharper_density).as_real_imag())
    grid_scores.append(max(real, (real + sqrt(3) * imaginary) / 2))
assert min(grid_scores) == 118901 * sqrt(3) / 10**6
print('PASS. The sharper rational density has minimum six-phase score 118901 sqrt(3)/1000000.')
