"""Exact rational witnesses for descent and phase averaging of spherical holonomy."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement, product
from pathlib import Path
from random import Random
from runpy import run_path

transport = run_path(str(Path(__file__).with_name("ch39-finite-shortest-arc-holonomy.py")))
loop, matmul = transport["loop"], transport["mul"]

ONE = (1, 0, 0, 0)
I = (0, 1, 0, 0)
J = (0, 0, 1, 0)
K = (0, 0, 0, 1)
PAULI_SIGNS = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))


def multiply(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def conjugate(q):
    return q[0], -q[1], -q[2], -q[3]


def act(matrix, q):
    return tuple(sum(a*b for a, b in zip(row, q)) for row in matrix)


def hopf(q):
    return multiply(multiply(q, I), conjugate(q))


def dot(p, q):
    return sum(a*b for a, b in zip(p, q))


def phase_mean(matrix, q):
    # A quarter phase reverses the transverse part of the Hopf image.
    return tuple((a+b)/2 for a, b in zip(
        hopf(act(matrix, q)), hopf(act(matrix, multiply(q, I)))))


def certify(triangle, expected_cos, expected_alignment):
    holonomy = loop(*triangle)
    assert act(holonomy, ONE) == ONE
    plane_cos = (sum(holonomy[i][i] for i in range(4))-2)/2
    pole_alignment = dot(I, act(holonomy, I))
    assert plane_cos == expected_cos
    assert pole_alignment == expected_alignment

    for q in (ONE, I, J, K, (Q(3,5), 0, Q(4,5), 0)):
        q_phase = multiply(q, I)
        assert hopf(q) == hopf(q_phase)
        a, b = hopf(act(holonomy, q)), hopf(act(holonomy, q_phase))
        assert sum((x-y)**2 for x, y in zip(a,b)) == 4*(1-pole_alignment**2)
        # Closed transport fixing 1 acts by quaternion conjugation.
        expected = tuple(pole_alignment*x for x in act(holonomy, hopf(q)))
        assert phase_mean(holonomy, q) == expected

    # In the normalized Choi matrix, the Bell basis diagonalizes D_c.
    bell_vectors = ((1, 0, 0, 1), (1, 0, 0, -1),
                    (0, 1, 1, 0), (0, 1, -1, 0))
    choi = [[pole_alignment*Q(a*b,2) + (1-pole_alignment)*Q(i==j,4)
             for j, b in enumerate(bell_vectors[0])]
            for i, a in enumerate(bell_vectors[0])]
    eigenvalues = ((1+3*pole_alignment)/4, (1-pole_alignment)/4)
    for vector, value in zip(bell_vectors, (eigenvalues[0],)+(eigenvalues[1],)*3):
        assert act(choi, vector) == tuple(value*x for x in vector)
    print("angle cosine =", plane_cos, "pole alignment =", pole_alignment,
          "fibre diameter squared =", 4*(1-pole_alignment**2),
          "normalized Choi spectrum (simple, triple) =", eigenvalues)
    return holonomy, eigenvalues


def certify_echo(holonomy, expected_alignment, expected_return):
    inverse = tuple(zip(*holonomy))
    alignment = dot(I, act(holonomy, I))
    assert alignment == expected_alignment
    assert alignment == dot(I, act(inverse, I))
    assert alignment >= Q(-1, 3)

    # No middle reset: every representative is returned by the inverse map.
    echo = matmul(inverse, holonomy)
    assert phase_mean(echo, ONE) == I
    retained = (1 + dot(I, phase_mean(echo, ONE))) / 2
    assert retained == 1

    # The second phase-average acts affinely on the first map's mixed output.
    first_mean = phase_mean(holonomy, ONE)
    reset_mean = tuple(alignment*x for x in act(inverse, first_mean))
    # At the midpoint the transported pure ray is retained, while its phase
    # is independently redrawn. Two antipodal transverse samples suffice
    # for each phase average.
    samples = [
        hopf(act(inverse, multiply(act(holonomy, first_phase), reset_phase)))
        for first_phase in (ONE, I)
        for reset_phase in (ONE, I)
    ]
    sampled_mean = tuple(sum(component)/4 for component in zip(*samples))
    assert sampled_mean == reset_mean
    reset = (1 + dot(I, reset_mean)) / 2
    assert reset == expected_return
    assert retained - reset == (1-alignment**2)/2
    print("echo pole alignment =", alignment, "retained phase return =", retained,
          "middle phase reset return =", reset, "gap =", retained-reset)


def certify_pauli_control(holonomy, alignment, expected_return):
    # Pauli conjugations are half-turns about the three Bloch axes.
    pauli_axes = (ONE, I, J, K)
    weights = ((1+3*alignment)/4,) + ((1-alignment)/4,)*3
    assert min(weights) >= 0 and sum(weights) == 1
    inverse = tuple(zip(*holonomy))

    for ray in (I, J, K):
        forward = [
            act(holonomy, multiply(multiply(pauli, ray), conjugate(pauli)))
            for pauli in pauli_axes
        ]
        single_mean = tuple(
            sum(weight*value for weight, value in zip(weights, component))
            for component in zip(*forward)
        )
        assert single_mean == tuple(alignment*value for value in act(holonomy, ray))

        independent_mean = [Q(0)]*4
        for first_index, (first_weight, state) in enumerate(zip(weights, forward)):
            unrotated = act(inverse, state)
            for second_index, (second_weight, pauli) in enumerate(zip(weights, pauli_axes)):
                returned = multiply(multiply(pauli, unrotated), conjugate(pauli))
                if first_index == second_index:
                    assert returned == ray
                for index, component in enumerate(returned):
                    independent_mean[index] += first_weight*second_weight*component
        assert tuple(independent_mean) == tuple(alignment**2*value for value in ray)
        assert (1+dot(ray, independent_mean))/2 == expected_return

    print("Pauli control weights =", weights, "shared-label return =", 1,
          "independent-label return =", expected_return)


def certify_phase_moment(holonomy, alignment, biased_gap_squared):
    # This rational phase exercises both components of the second moment.
    phase = (Q(3, 5), Q(4, 5), 0, 0)
    phases = (phase, multiply(phase, I))
    references = (ONE, (Q(1, 2),) * 4)
    cases = ((Q(1, 2), 0, 0), (Q(3, 4), Q(1, 4), biased_gap_squared))

    for first_weight, expected_moment_squared, expected_gap_squared in cases:
        weights = (first_weight, 1 - first_weight)
        real_moment = sum(p * (a*a - b*b) for p, (a, b, _, _) in zip(weights, phases))
        imaginary_moment = sum(p * 2*a*b for p, (a, b, _, _) in zip(weights, phases))
        moment_squared = real_moment**2 + imaginary_moment**2
        assert moment_squared == expected_moment_squared
        assert 4 * moment_squared * (1 - alignment**2) == expected_gap_squared

        for q in references:
            means = []
            for origin in (q, multiply(q, I)):
                outputs = [hopf(act(holonomy, multiply(origin, u))) for u in phases]
                means.append(tuple(sum(p * value for p, value in zip(weights, component))
                                   for component in zip(*outputs)))

            ideal = phase_mean(holonomy, q)
            assert 4 * sum((a - b)**2 for a, b in zip(means[0], ideal)) == expected_gap_squared
            assert sum((a - b)**2 for a, b in zip(*means)) == expected_gap_squared

        print("phase pole alignment =", alignment, "first phase weight =", first_weight,
              "second moment squared =", moment_squared, "phase-origin gap squared =", expected_gap_squared)


def certify_signed_rotor(a, b, c):
    x, y, z = dot(a, b), dot(b, c), dot(a, c)
    assert min(x, y, z) > -1
    b_based = multiply(conjugate(a), b)
    c_based = multiply(conjugate(a), c)
    u, v = (0, *b_based[1:]), (0, *c_based[1:])
    normal = (0, *multiply(u, v)[1:])
    denominator = 1 + x + y + z
    gram_det = 1 + 2*x*y*z - x*x - y*y - z*z
    norm_squared = denominator**2 + gram_det
    assert dot(normal, normal) == gram_det
    assert norm_squared == 2*(1+x)*(1+y)*(1+z) > 0

    rotor = (denominator, *normal[1:])
    forward = loop(a, b, c)
    backward = loop(a, c, b)
    for q in (ONE, I, J, K):
        based = multiply(conjugate(a), q)
        numerator = multiply(multiply(rotor, based), conjugate(rotor))
        rotated = multiply(a, tuple(value * Q(1, norm_squared) for value in numerator))
        assert act(forward, q) == rotated
        assert act(backward, rotated) == q
    return denominator, normal, gram_det


def rational_unit_quaternion(rng):
    vector = tuple(rng.randrange(-5, 6) for _ in range(3))
    squared = sum(x*x for x in vector)
    return (Q(1-squared, 1+squared), *(Q(2*x, 1+squared) for x in vector))


def certify_signed_rotor_controls():
    b = (Q(3, 5), Q(4, 5), 0, 0)
    c = (Q(3, 5), 0, Q(4, 5), 0)
    assert certify_signed_rotor(ONE, b, c) == (Q(64, 25), (0, 0, 0, Q(16, 25)), Q(256, 625))
    assert certify_signed_rotor(ONE, b, (Q(-2, 3), Q(-2, 3), Q(1, 3), 0)) == (
        0, (0, 0, 0, Q(4, 15)), Q(16, 225))
    assert certify_signed_rotor(ONE, (Q(-3, 5), Q(4, 5), 0, 0), (Q(-3, 5), Q(-4, 5), 0, 0)) == (
        Q(-12, 25), (0, 0, 0, 0), 0)

    rng = Random(8453)
    tested = 0
    for _ in range(80):
        a, b, c = (rational_unit_quaternion(rng) for _ in range(3))
        if min(dot(a, b), dot(b, c), dot(a, c)) > -1:
            certify_signed_rotor(a, b, c)
            tested += 1
    assert tested == 80
    print("signed rotor: three endpoint controls and", tested, "rational forward and reverse matrices")


def certify_independent_purity():
    base = (Q(3, 5), Q(4, 5), 0, 0)
    curved = (Q(3, 5), 0, Q(4, 5), 0)
    flat = conjugate(base)
    for end, expected_cos in ((curved, Q(15, 17)), (flat, Q(1))):
        triangle = tuple(multiply(base, vertex) for vertex in (ONE, base, end))
        assert triangle[0] == base
        holonomy = loop(*triangle)
        angle_cos = Q(sum(holonomy[i][i] for i in range(4)) - 2, 2)
        assert angle_cos == expected_cos

        # Embed the starting quaternion as the normalized eight-slot amplitude.
        amplitude = triangle[0] + (0,) * 4
        for eta, expected_deficit in ((0, Q(0)), (1, Q(288, 625))):
            omega = tuple(tuple(a * b if i == j else (1 - eta) * a * b
                                for j, b in enumerate(amplitude))
                          for i, a in enumerate(amplitude))
            squared = matmul(omega, omega)
            deficit = 1 - sum(squared[i][i] for i in range(8))
            assert deficit == expected_deficit
            print("shared start: angle cosine =", angle_cos, "pinching =", eta,
                  "purity deficit =", deficit)


def certify_skew_phase_channel():
    cases = (
        (Q(0), Q(1, 2), True),
        (Q(0), Q(3, 5), False),
        (Q(-1, 3), Q(0), True),
        (Q(-1, 3), Q(1, 20), False),
        (Q(1), Q(0), True),
        (Q(3, 10), Q(0), True),
        (Q(3, 10), Q(2, 5), True),
    )
    for c, skew, expected_cp in cases:
        # Row-major real and imaginary parts of twice the output on each E_ij.
        # Dividing by four gives each block of the normalized Choi matrix.
        zeros = (0,) * 4
        real_blocks = ((1+c, 0, 0, 1-c), (0, 2*c, 0, 0),
                       (0, 0, 2*c, 0), (1-c, 0, 0, 1+c))
        imag_blocks = (zeros, (0, -2*skew, 0, 0), (0, 0, 2*skew, 0), zeros)
        assert tuple(block[0] + block[3] for block in real_blocks) == (2, 0, 0, 2)
        assert all(block[0] + block[3] == 0 for block in imag_blocks)
        choi = []
        for row in range(4):
            entries = []
            for col in range(4):
                block = 2 * (row // 2) + col // 2
                entry = 2 * (row % 2) + col % 2
                entries.append((Q(real_blocks[block][entry], 4),
                                Q(imag_blocks[block][entry], 4)))
            choi.append(entries)
        assert all(choi[i][j] == (choi[j][i][0], -choi[j][i][1])
                   for i in range(4) for j in range(4))
        assert all(choi[i][j] == (0, 0)
                   for i, j in ((0, 1), (0, 2), (1, 2), (1, 3), (2, 3)))
        assert choi[1][1] == choi[2][2] == (Q(1-c, 4), 0)
        off_real, off_imag = choi[0][3]
        corner_det = choi[0][0][0] * choi[3][3][0] - off_real**2 - off_imag**2
        assert 16 * corner_det == (1-c)*(1+3*c) - 4*skew**2
        cp = all(choi[i][i][0] >= 0 for i in range(4)) and corner_det >= 0
        assert cp == expected_cp
        print("ray-dependent phase: c =", c, "skew =", skew,
              "Choi corner determinant =", corner_det, "CP =", cp)

        # Transpose the second tensor index of the Bell output.
        partial_transpose = [
            [choi[2 * i + l][2 * k + j] for k in range(2) for l in range(2)]
            for i in range(2) for j in range(2)
        ]
        assert all(partial_transpose[i][j] == (0, 0)
                   for i in range(4) for j in range(4)
                   if i != j and (i, j) not in ((1, 2), (2, 1)))
        assert partial_transpose[1][1] == partial_transpose[2][2] == (Q(1-c, 4), 0)
        off_real, off_imag = partial_transpose[1][2]
        off_norm_squared = off_real**2 + off_imag**2
        assert 4 * off_norm_squared == c**2 + skew**2
        if c == Q(3, 10):
            off_norm, expected_minimum = {
                Q(0): (Q(3, 20), Q(1, 40)),
                Q(2, 5): (Q(1, 4), Q(-3, 40)),
            }[skew]
            assert off_norm**2 == off_norm_squared
            minimum = min(partial_transpose[0][0][0], partial_transpose[3][3][0],
                          partial_transpose[1][1][0] - off_norm)
            assert minimum == expected_minimum
            print("Bell output: c =", c, "skew =", skew,
                  "minimum partial-transpose eigenvalue =", minimum)

    # A positive Bloch contraction can fail complete positivity on a Bell input.
    assert Q(3, 5)**2 < 1
    assert Q(1, 4) - Q(3, 5)/2 == Q(-1, 20)

    # Compare the Pauli mixture followed by a rotation on the three Bloch axes.
    weights = (Q(23, 40), Q(7, 40), Q(7, 40), Q(3, 40))
    assert all(weight >= 0 for weight in weights) and sum(weights) == 1
    diagonal = tuple(sum(weight * sign for weight, sign in zip(weights, signs))
                     for signs in zip(*PAULI_SIGNS))
    frame = ((Q(3, 5), Q(-4, 5), 0), (Q(4, 5), Q(3, 5), 0), (0, 0, 1))
    transfer = tuple(tuple(frame[i][j] * diagonal[j] for j in range(3)) for i in range(3))
    assert transfer == ((Q(3, 10), Q(-2, 5), 0), (Q(2, 5), Q(3, 10), 0),
                        (0, 0, Q(3, 10)))


def rational_phase_weights(real, imag, phases, moments):
    """Find the triangle containing the target and give its barycentric weights."""
    origin_x, origin_y = moments[0]
    target_x, target_y = real - origin_x, imag - origin_y
    for index in range(1, len(moments) - 1):
        point_x, point_y = moments[index]
        next_x, next_y = moments[index + 1]
        first_x, first_y = point_x - origin_x, point_y - origin_y
        second_x, second_y = next_x - origin_x, next_y - origin_y
        determinant = first_x * second_y - first_y * second_x
        first_weight = (target_x * second_y - target_y * second_x) / determinant
        second_weight = (first_x * target_y - first_y * target_x) / determinant
        origin_weight = 1 - first_weight - second_weight
        if min(origin_weight, first_weight, second_weight) >= 0:
            return ((phases[0], origin_weight), (phases[index], first_weight),
                    (phases[index + 1], second_weight))
    raise AssertionError("second moment outside the rational phase pentagon")


def certify_rational_phase_preparation():
    phase = (Q(4, 5), Q(3, 5), 0, 0)
    phase_squared = multiply(phase, phase)
    phases = (ONE, phase, phase_squared, conjugate(phase_squared), conjugate(phase))
    moments = tuple(multiply(value, value)[:2] for value in phases)
    assert all(dot(value, value) == 1 for value in phases)
    edges = tuple(zip(moments, moments[1:] + moments[:1]))
    assert all(x * v - y * u > 0 for (x, y), (u, v) in edges)
    edge_distances_squared = tuple((1 + dot(start, stop)) / 2 for start, stop in edges)
    assert min(edge_distances_squared) == Q(16, 25) > Q(1, 2)

    b = (Q(3, 5), Q(4, 5), 0, 0)
    end = (Q(-5, 13), 0, Q(12, 13), 0)
    rotor = (Q(4, 5), 0, 0, Q(3, 5))
    reverse_rotor = conjugate(rotor)
    transport_matrix = loop(ONE, b, end)
    for basis in (ONE, I, J, K):
        assert act(transport_matrix, basis) == multiply(multiply(rotor, basis), reverse_rotor)
    axial_vector = multiply(multiply(reverse_rotor, I), rotor)
    c = axial_vector[1]
    transverse = (0, 0, *axial_vector[2:])
    quadrature = multiply(I, transverse)
    radius_squared = dot(transverse, transverse)
    assert c == Q(7, 25) and radius_squared == 1-c*c
    skew, scaled_length = Q(28, 75), Q(7, 15)
    assert c*c + skew*skew == scaled_length**2 <= ((1+c)/2)**2
    assert (1-c-2*c)/4 == Q(1, 25)
    assert (1-c-2*scaled_length)/4 == Q(-4, 75)

    rng = Random(8449)
    for q in (ONE, I, J, K, *(rational_unit_quaternion(rng) for _ in range(16))):
        ray = hopf(q)
        cross = multiply(I, ray)
        target = (0, *(skew * value for value in cross[1:]))
        local_target = multiply(multiply(conjugate(q), target), q)
        real = dot(local_target, transverse) / radius_squared
        imag = dot(local_target, quadrature) / radius_squared
        assert real**2 + imag**2 <= Q(1, 2)
        weighted_phases = rational_phase_weights(real, imag, phases, moments)
        assert all(weight >= 0 for _, weight in weighted_phases)
        assert sum(weight for _, weight in weighted_phases) == 1
        samples = []
        for phase, weight in weighted_phases:
            transported = act(transport_matrix, multiply(q, phase))
            restored = multiply(multiply(reverse_rotor, hopf(transported)), rotor)
            samples.append(tuple(weight * component for component in restored))
        mean = tuple(map(sum, zip(*samples)))
        assert mean == tuple(c * component + bias for component, bias in zip(ray, target))
    print("five rational Hopf phases: 20 rays, c =", c, "skew =", skew,
          "Bell partial-transpose minima =", Q(1, 25), Q(-4, 75))
    return c, skew, scaled_length


def werner_pauli_coupling(weights, difference_probability):
    """Joint Pauli weights with equal probabilities for the three nonzero differences."""
    identity, transverse, _, axial = weights
    r = difference_probability
    iz = max(0, r - transverse)
    ix = max(0, (r + iz - axial) / 2)
    xy, xz = r / 2 - iz, r / 2 - ix
    return (
        (identity - 2*ix - iz, ix, ix, iz),
        (ix, transverse - r + iz, xy, xz),
        (ix, xy, transverse - r + iz, xz),
        (iz, xz, xz, axial - r - iz + 2*ix),
    )


def certify_werner_pair(c, skew, length):
    weights = ((1+c+2*length)/4, (1-c)/4, (1-c)/4, (1+c-2*length)/4)
    assert min(weights) >= 0 and sum(weights) == 1
    frame = ((c/length, -skew/length, 0), (skew/length, c/length, 0), (0, 0, 1))
    rotations = tuple(
        tuple(tuple(entry * sign for entry, sign in zip(row, signs)) for row in frame)
        for signs in PAULI_SIGNS
    )
    local_transfer = tuple(tuple(
        sum(weight * rotation[i][j] for weight, rotation in zip(weights, rotations))
        for j in range(3)) for i in range(3))
    assert local_transfer == ((c, -skew, 0), (skew, c, 0), (0, 0, c))
    max_difference = min(Q(1, 3), weights[2] + weights[3])
    pair_products = tuple(
        tuple(matmul(left, tuple(zip(*right))) for right in rotations)
        for left in rotations
    )
    for t, expected_chsh in ((Q(-1, 15), Q(14, 75)), (Q(0), Q(0)),
                             (Q(3, 4), Q(21, 10)), (Q(1), Q(14, 5))):
        r = (1-t)/4
        coupling = werner_pauli_coupling(weights, r)
        assert 0 <= r <= max_difference
        assert min(min(row) for row in coupling) >= 0
        assert tuple(map(sum, coupling)) == tuple(map(sum, zip(*coupling))) == weights

        # The input singlet has correlation matrix -I. Each branch gives -R_i R_j^T.
        correlation = tuple(tuple(
            -sum(coupling[i][j] * pair_products[i][j][axis][other]
                 for i in range(4) for j in range(4))
            for other in range(3)) for axis in range(3))
        assert correlation == ((-t, 0, 0), (0, -t, 0), (0, 0, -t))
        chsh = abs(-Q(6, 5)*correlation[0][0] - Q(8, 5)*correlation[1][1])
        assert chsh == expected_chsh
        print("two-cell singlet: Werner parameter =", t, "CHSH (rational settings) =", chsh)

    assert 1 - 4*max_difference == Q(-1, 15)
    assert sum(weights[2:]) == Q(4, 15)
    assert werner_pauli_coupling(weights, Q(4, 15)) == tuple(
        tuple(Q(value, 150) for value in row)
        for row in ((30, 20, 20, 13), (20, 0, 7, 0), (20, 7, 0, 0), (13, 0, 0, 0))
    )


PAULI = (
    ((1, 0), (0, 1)),
    ((0, 1), (1, 0)),
    ((0, -1j), (1j, 0)),
    ((1, 0), (0, -1)),
)


def tensor(left, right):
    return [[left[i][k] * right[j][l] for k, l in product(range(2), repeat=2)]
            for i, j in product(range(2), repeat=2)]


def matrix_sum(*terms):
    size = len(terms[0][1])
    return [[sum(scale * matrix[i][j] for scale, matrix in terms) for j in range(size)]
            for i in range(size)]


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def real_fraction(value, denominator):
    # Complex components stay small Gaussian integers until this division.
    assert value.imag == 0 and value.real == int(value.real)
    return Q(int(value.real), denominator)


def signed_product_preparation(left, right, left_sign, right_sign):
    identity = PAULI[0]
    return tensor(matrix_sum((1, identity), (left_sign, left)),
                  matrix_sum((1, identity), (right_sign, right)))


def certify_fixed_replacement_channel():
    """Replay raw Bell and Pauli readouts of one fixed replacement per visibility."""
    identity, x, y, z = PAULI
    axes = (x, y, z)
    identity_pair = tensor(identity, identity)
    diagonal = tuple(tensor(axis, axis) for axis in axes)
    cycle = ((x, y), (y, z), (z, x))
    observed = tuple(tensor(left, right) for left, right in cycle)
    a, b, c = observed
    assert matmul(a, b) == matmul(b, a) == matrix_sum((-1, c))
    pure = matrix_sum((1, identity_pair), (1, a), (1, b), (-1, c))
    assert pure == [[pure[j][i].conjugate() for j in range(4)] for i in range(4)]
    assert trace(pure) == 4 and matmul(pure, pure) == matrix_sum((4, pure))

    # Unit trace preparations and projector effects are represented by 4 times their matrices.
    signed = tuple(product((1, -1), repeat=2))

    bell = {
        (s, t): matrix_sum((1, identity_pair), (s, diagonal[0]), (t, diagonal[1]),
                          (-s * t, diagonal[2]))
        for s, t in signed
    }
    assert all(trace(effect) == 4 and matmul(effect, effect) == matrix_sum((4, effect))
               for effect in bell.values())
    assert matrix_sum(*((1, effect) for effect in bell.values())) == matrix_sum((4, identity_pair))
    singlet = bell[(-1, -1)]
    preparations = tuple(signed_product_preparation(left, right, s, t)
                         for left, right in product(axes, repeat=2) for s, t in signed)
    assert all(trace(preparation) == 4 for preparation in (singlet, *preparations))
    local = tuple(tensor(axis, identity) for axis in axes) + tuple(tensor(identity, axis) for axis in axes)
    visibilities = (Q(0), Q(1, 4), Q(1, 3), Q(1, 2), Q(1))

    for visibility in visibilities:
        denominator = visibility.denominator
        numerator = visibility.numerator
        replacement = matrix_sum((numerator, pure), (denominator - numerator, identity_pair))

        def expectation(preparation, observable):
            output = matrix_sum((trace(preparation), replacement))
            value = trace(matmul(output, observable))
            return real_fraction(value, 16 * denominator)

        assert all(expectation(preparation, axis) == 0
                   for preparation in (singlet, *preparations) for axis in local)
        probabilities = tuple(expectation(singlet, effect) / 4 for effect in bell.values())
        assert probabilities == (Q(1, 4),) * 4

        readings, balanced_readings = [], []
        for (left, right), observable in zip(cycle, observed):
            raw = tuple(expectation(signed_product_preparation(left, right, s, t), observable)
                        for s, t in signed)
            assert raw == (raw[0],) * 4
            balanced_readings.append(sum(s * t * mean for (s, t), mean in zip(signed, raw)) / 4)
            readings.append(raw[0])
        assert readings == [visibility, visibility, -visibility]
        assert balanced_readings == [0, 0, 0]
        slack = min(1 + sum(sign * mean for sign, mean in zip(pattern, readings))
                    for pattern in PAULI_SIGNS)
        assert (slack >= 0) == (visibility <= Q(1, 3))
        assert max(0, -slack / 3) == max(0, visibility - Q(1, 3))

    print("fixed replacement channel: uniform operational marginals, "
          f"raw Bell probabilities {', '.join(map(str, probabilities))}, "
          f"positive-input readings {', '.join(map(str, readings))}, "
          f"balanced signed readings {', '.join(map(str, balanced_readings))}")
    print(f"fixed replacement visibility: {len(visibilities)} exact controls, compatible through 1/3, "
          "sharp coordinatewise tolerance max(0, v - 1/3)")


def matrix_adjoint(matrix):
    return tuple(tuple(value.conjugate() for value in column) for column in zip(*matrix))


def matrix_conjugate(operator, matrix):
    return matmul(matmul(operator, matrix), matrix_adjoint(operator))


def abs_square(value):
    return value.real**2 + value.imag**2


def singlet_labelled_bell():
    identity = PAULI[0]
    pair_identity = tensor(identity, identity)
    diagonal = tuple(tensor(axis, axis) for axis in PAULI[1:])
    singlet = matrix_sum((1, pair_identity), *((-1, axis) for axis in diagonal))
    bell = tuple(matrix_conjugate(tensor(identity, axis), singlet) for axis in PAULI)
    assert all(trace(effect) == 4 and matmul(effect, effect) == matrix_sum((4, effect))
               for effect in bell)
    assert matrix_sum(*((1, effect) for effect in bell)) == matrix_sum((4, pair_identity))
    return bell


def bell_xor_law(transition, sampling_law):
    return tuple(sum(sampling_law[i] * transition[i][i ^ k] for i in range(4))
                 for k in range(4))


def certify_correlated_phase_bell_calibration():
    """Compare the singlet-only Bell law with the uniformly labeled transition law."""
    identity = PAULI[0]
    phase = ((1, 0), (0, 1j))
    phase_pair = tensor(phase, phase)
    inverse_pair = matrix_adjoint(phase_pair)
    bell = singlet_labelled_bell()

    def expectation(noise, preparation, observable, scale=1):
        # Preparation and Bell effects have numerator four times the normalized matrix.
        value = sum(trace(matmul(matrix_conjugate(unitary, preparation), observable))
                    for unitary in (phase_pair, inverse_pair))
        mixed_value = trace(preparation) * trace(observable)
        return ((1 - noise) * real_fraction(value, 8 * scale)
                + noise * real_fraction(mixed_value, 16 * scale))

    def local_calibration(noise, on_left):
        transfer = []
        for prepared, measured in product(range(1, 4), repeat=2):
            means = []
            for sign in (1, -1):
                eigenstate = matrix_sum((1, identity), (sign, PAULI[prepared]))
                preparation = tensor(eigenstate, identity) if on_left else tensor(identity, eigenstate)
                observable = tensor(PAULI[measured], identity) if on_left else tensor(identity, PAULI[measured])
                means.append(expectation(noise, preparation, observable))
            assert sum(means) == 0
            value = (means[0] - means[1]) / 2
            assert value == ((1 - noise) if prepared == measured == 3 else 0)
            if prepared == measured:
                transfer.append(value)
        return tuple((1 + sum(sign * value for sign, value in zip(signs, transfer))) / 4
                     for signs in PAULI_SIGNS)

    coupling = run_path(str(Path(__file__).with_name("ch39-pauli-coupling-reconstruct.py")))
    cells = coupling["CELLS"]
    marginals = coupling["marginals"]
    cycles = (((1, 2), (2, 3), (3, 1)), ((1, 3), (3, 2), (2, 1)))

    def readouts(table, axes):
        return tuple(sum(mass * PAULI_SIGNS[i][a - 1] * PAULI_SIGNS[j][b - 1]
                         for i, row in enumerate(table) for j, mass in enumerate(row))
                     for a, b in axes)

    def low_noise_witness(noise):
        weights = {(0, 0): (1 - noise) / 2, (3, 3): (1 - noise) / 2}
        for cell in ((0, 1), (1, 3), (2, 2), (3, 0)):
            weights[cell] = noise / 4
        return tuple((weights.get((i, j), 0) + weights.get((i ^ 3, j ^ 3), 0)) / 2
                     for i, j in cells)

    def raw_witness(noise):
        if noise <= Q(1, 2):
            weights = low_noise_witness(noise)
        else:
            weights = tuple(2 * (1 - noise) * value + (2 * noise - 1) / 16
                            for value in low_noise_witness(Q(1, 2)))
        return tuple(weights[offset:offset + 4] for offset in range(0, 16, 4))

    # The obstructing XY sign can disagree on a typical-typical cell only at XOR Z.
    for i, j in cells:
        if i in (0, 3) and j in (0, 3) and PAULI_SIGNS[i][0] * PAULI_SIGNS[j][1] == -1:
            assert i ^ j == 3

    noise_values = tuple(Q(i, 32) for i in range(33))
    for noise in noise_values:
        left, right = (local_calibration(noise, on_left) for on_left in (True, False))
        typical_weight = (1 - noise) / 2 + noise / 4
        assert left == right == (typical_weight, noise / 4, noise / 4, typical_weight)
        bell_transition = tuple(
            tuple(expectation(noise, preparation, effect, scale=4) for effect in bell)
            for preparation in bell
        )
        assert all(row == tuple((1 - noise) * (label == image) + noise / 4 for label in range(4))
                   for row, image in zip(bell_transition, (0, 2, 1, 3)))
        singlet_only = bell_transition[0]
        averaged_xor = bell_xor_law(bell_transition, (Q(1, 4),) * 4)
        assert singlet_only == (1 - 3 * noise / 4, noise / 4, noise / 4, noise / 4)
        assert averaged_xor == left

        for a, b in cycles[0] + cycles[1]:
            axis_a, axis_b = PAULI[a], PAULI[b]
            observable = tensor(axis_a, axis_b)
            signed_means = []
            for s, t in product((1, -1), repeat=2):
                preparation = signed_product_preparation(axis_a, axis_b, s, t)
                raw_mean = expectation(noise, preparation, observable)
                assert raw_mean == 0
                signed_means.append(s * t * raw_mean)
            assert sum(signed_means) / 4 == 0

        # Cross-class cells are exactly XOR X or Y. Each rare-rare cell counts twice
        # in the sum of rare marginals. A typical mismatch uses the XOR Z budget.
        cross_mass = singlet_only[1] + singlet_only[2]
        rare_rare_mass = (sum(left[1:3]) + sum(right[1:3]) - cross_mass) / 2
        mismatch_bound = cross_mass + rare_rare_mass + singlet_only[3]
        radius = max(0, 1 - 2 * mismatch_bound)
        assert radius == max(0, 1 - 2 * noise)

        witness = raw_witness(noise)
        assert min(min(row) for row in witness) >= 0
        assert marginals(witness) == (left, right, singlet_only)
        assert readouts(witness, cycles[0]) == (radius, 0, 0)
        transpose = tuple(zip(*witness))
        assert marginals(transpose) == (left, right, singlet_only)
        assert readouts(transpose, cycles[1]) == (0, 0, radius)

        averaged_witness = tuple(tuple(
            (1 - noise) * Q(i in (0, 3) and j in (0, 3), 4) + noise / 16
            for j in range(4)) for i in range(4))
        assert min(min(row) for row in averaged_witness) >= 0
        assert marginals(averaged_witness) == (left, right, averaged_xor)
        assert all(readouts(averaged_witness, axes) == (0, 0, 0) for axes in cycles)

    print(f"correlated phase Bell calibration: {len(noise_values)} exact noise values, "
          "both directions and all signed preparations")
    print("singlet-only tolerance max(0, 1-2ε), uniformly labeled Bell XOR tolerance 0")


def weighted_trace(kraus, preparation, observable, scale=1):
    # Apply rational weights after forming the small Gaussian-integer matrix traces.
    return sum(weight * real_fraction(trace(matmul(matrix_conjugate(operator, preparation), observable)), scale)
               for weight, operator in kraus)


def assert_trace_preserving(kraus):
    gram = tuple((weight, matmul(matrix_adjoint(operator), operator)) for weight, operator in kraus)
    assert all(weight >= 0 for weight, _ in gram)
    for i, j in product(range(4), repeat=2):
        assert sum(weight * real_fraction(matrix[i][j].real, 1) for weight, matrix in gram) == (i == j)
        assert sum(weight * real_fraction(matrix[i][j].imag, 1) for weight, matrix in gram) == 0


def certify_uniform_bell_input():
    """Check one common Pauli table for uniform input and exact nonuniform obstructions."""
    labels = range(4)
    cells = tuple(product(labels, repeat=2))
    axes = (1, 2, 3)
    identity = PAULI[0]
    pauli_pair = {(i, j): tensor(PAULI[i], PAULI[j]) for i, j in cells}
    pair_identity = pauli_pair[0, 0]
    bell = singlet_labelled_bell()
    cycles = (((1, 2), (2, 3), (3, 1)), ((1, 3), (3, 2), (2, 1)))
    coupling = run_path(str(Path(__file__).with_name("ch39-pauli-coupling-reconstruct.py")))
    marginals = coupling["marginals"]
    uniform = (Q(1, 4),) * 4

    def certificate(kraus):
        assert_trace_preserving(kraus)

        table = tuple(tuple(sum(weight * real_fraction(
            abs_square(trace(matmul(pauli_pair[i, j], operator))), 16)
            for weight, operator in kraus) for j in labels) for i in labels)
        assert min(map(min, table)) >= 0 and sum(map(sum, table)) == 1

        transfer = {(a, b): weighted_trace(kraus, pauli, pauli, 4)
                    for (a, b), pauli in pauli_pair.items()}

        def character(axis, label):
            return 1 if axis == 0 else PAULI_SIGNS[label][axis - 1]

        for a, b in cells:
            predicted = sum(table[i][j] * character(a, i) * character(b, j) for i, j in cells)
            assert transfer[a, b] == predicted
            # For the identity axis use a mixed spectator. The other axes use both eigenstates.
            left_signs = (1, -1) if a else (1,)
            right_signs = (1, -1) if b else (1,)
            measured = 0
            for left_sign, right_sign in product(left_signs, right_signs):
                left = matrix_sum((1, identity), (left_sign, PAULI[a])) if a else identity
                right = matrix_sum((1, identity), (right_sign, PAULI[b])) if b else identity
                measured += left_sign * right_sign * weighted_trace(
                    kraus, tensor(left, right), pauli_pair[a, b], 4)
            assert measured / (len(left_signs) * len(right_signs)) == transfer[a, b]

        left = tuple((1 + sum(character(a, i) * transfer[a, 0] for a in axes)) / 4 for i in labels)
        right = tuple((1 + sum(character(b, j) * transfer[0, b] for b in axes)) / 4 for j in labels)
        transition = tuple(tuple(weighted_trace(kraus, preparation, effect, 16) for effect in bell)
                           for preparation in bell)
        assert all(min(row) >= 0 and sum(row) == 1 for row in transition)
        xor = bell_xor_law(transition, uniform)
        assert marginals(table) == (left, right, xor)
        for t in labels:
            assert sum(xor[label] * character(t, label) for label in labels) == transfer[t, t]
        return left, right, transition, transfer

    cnot = [[int(row == (col ^ (col // 2))) for col in labels] for row in labels]
    entangler = matrix_sum((3, pair_identity), (4j, pauli_pair[3, 3]))
    damping = (
        (Q(1, 4), tensor(((2, 0), (0, 1)), identity)),
        (Q(3, 4), tensor(((0, 1), (0, 0)), identity)),
    )
    assert weighted_trace(damping, pair_identity, pauli_pair[3, 0], 4) == Q(3, 4)
    channels = (
        ((Q(1), cnot),),
        ((Q(1, 25), entangler),),
        damping,
        ((Q(2, 125), entangler), *((Q(3, 5) * weight, operator) for weight, operator in damping)),
    )
    for kraus in channels:
        certificate(kraus)

    rotated = {}
    for axis in axes:
        kraus = tuple((Q(1, 8), tensor(gate, gate))
                      for gate in (matrix_sum((1, identity), (sgn * 1j, PAULI[axis])) for sgn in (1, -1)))
        left, right, transition, transfer = certificate(kraus)
        law = tuple(Q(label in (0, axis), 2) for label in labels)
        assert left == right == law
        assert all(transfer[pair] == 0 for cycle in cycles for pair in cycle)
        rotated[axis] = (law, transition)

    nonuniform_checked = 0
    axis_counts = dict.fromkeys(axes, 0)
    denominator = 12
    for samples in combinations_with_replacement(labels, denominator):
        sampling_law = tuple(Q(samples.count(label), denominator) for label in labels)
        if sampling_law == uniform:
            continue
        axis = next(axis for axis in axes if sampling_law[0] + sampling_law[axis] != Q(1, 2))
        law, transition = rotated[axis]
        xor = bell_xor_law(transition, sampling_law)
        mass_identity = sampling_law[0] + sampling_law[axis]
        assert xor == tuple(mass_identity if k == 0 else 1 - mass_identity if k == axis else 0
                            for k in labels)
        table = tuple(tuple(
            (xor[0] if i == j else xor[axis]) / 2 if i in (0, axis) and j in (0, axis) else 0
            for j in labels) for i in labels)
        assert min(map(min, table)) >= 0 and marginals(table) == (law, law, xor)
        for cycle in cycles:
            a, b = next(pair for pair in cycle if axis not in pair)
            assert all(PAULI_SIGNS[i][a - 1] * PAULI_SIGNS[j][b - 1] == (1 if i == j else -1)
                       for i, j in product((0, axis), repeat=2))
            readout = sum(table[i][j] * PAULI_SIGNS[i][a - 1] * PAULI_SIGNS[j][b - 1] for i, j in cells)
            assert readout == 2 * mass_identity - 1 != 0
        nonuniform_checked += 1
        axis_counts[axis] += 1
    print(f"uniform Bell input: {len(channels) + len(rotated)} exact CPTP channels, "
          "all 16 Pauli transfers and both operational local laws")
    print(f"nonuniform Bell input: {nonuniform_checked} denominator-{denominator} laws, "
          f"both cycles for each, selected axes {tuple(axis_counts.values())}")


def certify_biased_bell_calibration_obstruction():
    """Use only the calibrated local and Bell XOR laws to rule out the shared table."""
    labels = range(4)
    identity = PAULI[0]
    pair_identity = tensor(identity, identity)
    bell = singlet_labelled_bell()

    @cache
    def calibration(axis, same_sign, squared_sine):
        # Average the two angle-reversed product unitaries. Their even term has
        # rational coefficients; the odd term only retains its squared scale.
        direction = 1 if same_sign else -1
        generator = PAULI[axis]
        denominator = squared_sine.denominator
        numerator = squared_sine.numerator
        even = matrix_sum((denominator - numerator, pair_identity),
                          (-direction * numerator, tensor(generator, generator)))
        odd = matrix_sum((1, tensor(generator, identity)),
                         (direction, tensor(identity, generator)))
        kraus = ((Q(1, denominator**2), even), (squared_sine * (1 - squared_sine), odd))
        assert_trace_preserving(kraus)

        local_laws = []
        for side in (0, 1):
            local_axes = tuple(tensor(p, identity) if side == 0 else tensor(identity, p) for p in PAULI[1:])
            transfer = tuple(tuple(weighted_trace(kraus, prep, observable, 4) for observable in local_axes)
                             for prep in local_axes)
            expected = tuple(1 if measured == axis else 1 - 2 * squared_sine for measured in range(1, 4))
            assert transfer == tuple(tuple(value if i == j else 0 for j in range(3))
                                     for i, value in enumerate(expected))
            diagonal = tuple(transfer[i][i] for i in range(3))
            local_laws.append(tuple((1 + sum(sign * value for sign, value in zip(character, diagonal))) / 4
                                    for character in PAULI_SIGNS))
        expected_law = tuple(1 - squared_sine if i == 0 else squared_sine if i == axis else 0 for i in labels)
        assert local_laws == [expected_law, expected_law]

        change = 4 * squared_sine * (1 - squared_sine)
        transition = tuple(tuple(weighted_trace(kraus, preparation, effect, 16) for effect in bell)
                           for preparation in bell)
        for label, row in enumerate(transition):
            active = (label not in (0, axis)) if same_sign else (label in (0, axis))
            assert row == tuple(
                (1 - change if target == label else change if target == (label ^ axis) else 0)
                if active else int(target == label) for target in labels)
        return local_laws, transition

    def verify_axis(sampling_law, axis):
        first_mass = sampling_law[0] + sampling_law[axis]
        heavier = max(first_mass, 1 - first_mass)
        same_sign = first_mass < Q(1, 2)
        slope = 4 * heavier - 2
        optimum = (2 * heavier - 1) / (4 * heavier)
        optimum_gap = (2 * heavier - 1)**2 / (4 * heavier)
        assert 0 < optimum < 1
        # Match the linear and constant coefficients after completing the square.
        assert 8 * heavier * optimum == slope
        assert optimum_gap == 4 * heavier * optimum**2
        tangent = (2 * heavier - 1) / 2
        trial = tangent**2 / (1 + tangent**2)

        def gap(squared_sine):
            (left, right), transition = calibration(axis, same_sign, squared_sine)
            measured = bell_xor_law(transition, sampling_law)
            expected = 4 * heavier * squared_sine * (1 - squared_sine)
            assert measured == tuple(1 - expected if i == 0 else expected if i == axis else 0 for i in labels)
            difference = measured[axis] - left[axis] - right[axis]
            assert difference > 0
            assert difference == optimum_gap - 4 * heavier * (squared_sine - optimum)**2
            return difference

        trial_gap = gap(trial)
        assert gap(optimum) == optimum_gap
        return trial_gap, optimum_gap, same_sign

    denominator = 12
    nonuniform = axis_cases = 0
    trial_gaps, optimum_gaps, angle_choices = [], [], set()
    for samples in combinations_with_replacement(labels, denominator):
        law = tuple(Q(samples.count(label), denominator) for label in labels)
        axes = [axis for axis in range(1, 4) if law[0] + law[axis] != Q(1, 2)]
        assert bool(axes) == (law != (Q(1, 4),) * 4)
        nonuniform += bool(axes)
        for axis in axes:
            trial_gap, optimum_gap, same_sign = verify_axis(law, axis)
            trial_gaps.append(trial_gap)
            optimum_gaps.append(optimum_gap)
            angle_choices.add((axis, same_sign))
            axis_cases += 1
    assert angle_choices == set(product(range(1, 4), (False, True)))
    assert min(trial_gaps) == Q(46, 21025)
    assert min(optimum_gaps) == Q(1, 84)

    near_counts = ((301, 299, 300, 300), (299, 301, 300, 300))
    for counts in near_counts:
        law = tuple(Q(count, 1200) for count in counts)
        _, optimum_gap, _ = verify_axis(law, 3)
        assert optimum_gap == Q(1, 721200)
    print(f"Bell calibration obstruction: {nonuniform} nonuniform denominator-{denominator} laws, "
          f"{axis_cases} axis cases, both angle choices on all three axes")
    print(f"Calibration-only gap: smallest trial {min(trial_gaps)}, smallest optimum {min(optimum_gaps)}, "
          f"{len(near_counts)} denominator-1200 controls with optimum {optimum_gap}")


def signed_local_pauli_law(kraus, left):
    identity = PAULI[0]
    diagonal = []
    for pauli in PAULI[1:]:
        observable = tensor(pauli, identity) if left else tensor(identity, pauli)
        outcomes = []
        for sign in (1, -1):
            probe = matrix_sum((1, identity), (sign, pauli))
            prepared = tensor(probe, identity) if left else tensor(identity, probe)
            outcomes.append(sign * weighted_trace(kraus, prepared, observable, 4))
        diagonal.append(sum(outcomes) / 2)
    return tuple((1 + sum(sign * value for sign, value in zip(character, diagonal))) / 4
                 for character in PAULI_SIGNS)


def certify_bell_gap_with_off_axis_weight():
    """Replay a CPTP counterexample to retaining the rotation-family gap after support expands."""
    bell = singlet_labelled_bell()
    identity = PAULI[0]
    controls = ((5, 3, 0, 0), (0, 0, 0, 0), (5, 5, 5, 5), (3, 3, 0, 0), (0, 5, 4, 3))
    complement = {0: 5, 3: 4, 4: 3, 5: 0}
    for axis in range(1, 4):
        other_axes = tuple(i for i in range(1, 4) if i != axis)
        order = (0, axis, *other_axes)
        left_axis = tensor(PAULI[axis], identity)
        for amplitudes in controls:
            flip = dict(zip(order, amplitudes))
            stay = {i: complement[f] for i, f in flip.items()}
            # Each Bell matrix has trace 4. Each Kraus numerator therefore uses denominator 20.
            stay_matrix = matrix_sum(*((stay[i], bell[i]) for i in range(4)))
            flip_matrix = matmul(left_axis, matrix_sum(*((flip[i], bell[i]) for i in range(4))))
            kraus = ((Q(1, 400), stay_matrix), (Q(1, 400), flip_matrix))
            assert_trace_preserving(kraus)

            transition = tuple(tuple(weighted_trace(kraus, probe, effect, 16) for effect in bell)
                               for probe in bell)
            for i, row in enumerate(transition):
                assert row == tuple(Q(stay[i] ** 2, 25) if j == i
                                    else Q(flip[i] ** 2, 25) if j == (i ^ axis)
                                    else 0 for j in range(4))

            left = signed_local_pauli_law(kraus, True)
            right = signed_local_pauli_law(kraus, False)
            union_bound = 2 - left[0] - right[0]
            flip_cost = Q(sum(f ** 2 for f in flip.values()), 100)
            flip_cost += Q(sum((flip[i] - flip[j]) ** 2 for i, j in ((0, axis), other_axes)), 200)
            stay_cost = Q(sum(z ** 2 for z in stay.values()), 50) - Q(sum(stay.values()) ** 2, 200)
            assert union_bound == flip_cost + stay_cost

            if amplitudes == (5, 3, 0, 0):
                assert tuple(left[i] for i in order) == (Q(13, 20), Q(1, 4), Q(1, 20), Q(1, 20))
                assert left == right
                assert bell_xor_law(transition, (1, 0, 0, 0))[axis] == 1
                sharp_bound = sum(min(left[i], right[i ^ axis]) for i in range(4))
                assert 1 - union_bound == Q(3, 10) > Q(1, 4)
                assert 1 - sharp_bound == Q(2, 5)

    print(f"Off-axis calibration gap: {3 * len(controls)} exact channels, all three axes, "
          "singlet-input excess 3/10 over the union bound and 2/5 over the sharp XOR bound")


def singleton_matching_kraus(axis, bell, zero, shifted, other):
    """Build the singleton-cut channel from three integer amplitude ratios."""
    normalization = shifted ** 2 + 2 * other ** 2
    target_probability = 1 - Q(3 * zero ** 2, normalization)
    target = matmul(tensor(PAULI[axis], PAULI[0]), bell[0])
    kraus = [(target_probability / 16, target)]
    for branch in (1, 2, 3):
        # The Bell projectors in this replay are scaled by four.
        diagonal = matrix_sum((zero, bell[0]), (shifted, bell[branch]),
                              *((other, bell[a]) for a in (1, 2, 3) if a != branch))
        free_word = tensor(PAULI[branch], PAULI[axis])
        kraus.append((Q(1, 16 * normalization), matmul(free_word, diagonal)))
    return kraus


def certify_sharp_singlet_bell_calibration_gap():
    """Check the four-Kraus singleton-cut construction against actual signed calibrations."""
    bell = singlet_labelled_bell()
    labels = range(4)
    ratios = (Q(1), Q(13, 10), Q(3, 2))
    for axis in (1, 2, 3):
        for ratio in ratios:
            m, n = ratio.numerator, ratio.denominator
            c2 = 1 / (ratio ** 2 + 2)
            target_probability = 1 - 3 * c2 / 16
            kraus = singleton_matching_kraus(axis, bell, n, 4 * m, 4 * n)
            assert_trace_preserving(kraus)
            left = signed_local_pauli_law(kraus, True)
            right = signed_local_pauli_law(kraus, False)
            observed = weighted_trace(kraus, bell[0], bell[axis], 16)
            matching_bound = sum(min(left[i], right[i ^ axis]) for i in labels)
            assert observed == target_probability
            assert matching_bound == 1 + left[0] - right[axis]
            gap = observed - matching_bound
            assert gap == Q(3, 4) * (Q(1, 4) + 2 * ratio) / (ratio ** 2 + 2)
            if ratio == Q(13, 10):
                assert (observed, matching_bound, gap) == (Q(467, 492), Q(91, 246), Q(95, 164))
                assert gap > Q(9, 16)

    # For beta=(sqrt(129)-1)/8, beta²=2-beta/4. Multiplying
    # beta*(1/4+2*beta) reduces to the same coefficients as 2+beta².
    beta_squared = (Q(2), Q(-1, 4))
    numerator_at_root = (2 * beta_squared[0], Q(1, 4) + 2 * beta_squared[1])
    denominator_at_root = (2 + beta_squared[0], beta_squared[1])
    assert numerator_at_root == denominator_at_root
    # (8*beta+1)²=129 and beta>0 uniquely determines the square-root branch.
    assert (64 * beta_squared[0] + 1, 64 * beta_squared[1] + 16) == (129, 0)
    # beta*(1+sqrt(129)) = beta*(2+8*beta) = 16, so the gain is 3(1+sqrt(129))/64.
    assert (8 * beta_squared[0], 2 + 8 * beta_squared[1]) == (16, 0)
    print("Sharp singlet Bell calibration: 9 exact channels on all three axes, "
          "rational gap 95/164, radical optimum 3(1+sqrt(129))/64")


def certify_mixed_bell_calibration_gap():
    """Replay one maximizing channel from each side of the cut crossover."""
    bell = singlet_labelled_bell()
    labels = range(4)

    def check_channel(axis, kraus, mixture, cut, expected_lr, expected_transition, expected):
        assert_trace_preserving(kraus)
        left = signed_local_pauli_law(kraus, True)
        right = signed_local_pauli_law(kraus, False)
        assert (left, right) == expected_lr
        transition = tuple(tuple(weighted_trace(kraus, probe, effect, 16) for effect in bell)
                           for probe in bell)
        assert transition == expected_transition
        sampling_law = tuple((1 - mixture) / 4 + (mixture if a == 0 else 0) for a in labels)
        observed = bell_xor_law(transition, sampling_law)[axis]
        matching_bound = sum(min(left[i], right[i ^ axis]) for i in labels)
        assert matching_bound == sum(left[i] if i in cut else right[i ^ axis] for i in labels)
        assert (observed, matching_bound, observed - matching_bound) == expected

    for axis in (1, 2, 3):
        cut = {0, 3}
        target_pair = matrix_sum((1, bell[0]), (1, bell[3]))
        other_pair = matrix_sum((1, bell[1]), (1, bell[2]))
        target = matmul(tensor(PAULI[axis], PAULI[0]), target_pair)
        other = matmul(tensor(PAULI[1], PAULI[axis]), other_pair)
        pair_transition = tuple(tuple(int(b == (a ^ axis ^ (0 if a in cut else 1)))
                                      for b in labels) for a in labels)
        uniform = (Q(1, 4),) * 4
        pair_laws = ((uniform, (Q(1, 2), 0, 0, Q(1, 2))) if axis == 3 else
                     ((0, Q(1, 2), Q(1, 2), 0), uniform))
        check_channel(axis, ((Q(1, 16), target), (Q(1, 16), other)), Q(1, 2), cut,
                      pair_laws, pair_transition, (Q(3, 4), Q(1, 2), Q(1, 4)))

        mixture = Q(18, 23)
        s = 1 + 3 * mixture
        gamma = Q(11, 14)
        # The positive eigenvalue selects the singleton profile B/C=1/gamma, A/C=1/s.
        assert gamma ** 2 - gamma / (2 * s) == Q(1, 2)
        zero, shifted, other = 23, 98, 77
        assert (Q(zero, other), Q(shifted, other)) == (1 / s, 1 / gamma)
        norm = shifted ** 2 + 2 * other ** 2
        singleton_transition = []
        for a in labels:
            row = [Q(0)] * 4
            if a == 0:
                row[axis] = Q(6625, 7154)
            for branch in (1, 2, 3):
                amplitude = zero if a == 0 else shifted if a == branch else other
                row[a ^ axis ^ branch] = Q(amplitude ** 2, norm)
            singleton_transition.append(tuple(row))
        singleton_laws = ((Q(551, 8176),) + (Q(7625, 24528),) * 3,
                          tuple(Q(5875 if i == axis else 767, 8176) for i in labels))
        gap = Q(3, 4) * (gamma - (1 - mixture))
        assert gap > (s - 1) ** 2 / (4 * s)
        check_channel(axis, singleton_matching_kraus(axis, bell, zero, shifted, other),
                      mixture, {0}, singleton_laws, tuple(singleton_transition),
                      (Q(72875, 94024), Q(713, 2044), Q(549, 1288)))
        assert gap == Q(549, 1288)

    print("Mixed Bell calibration: six exact CPTP channels on all three axes, "
          "two-label cut at 1/2 gives 3/4 - 1/2 = 1/4, "
          "singleton cut at 18/23 gives 72875/94024 - 713/2044 = 549/1288")


def certify_nonsymmetric_bell_calibration_gap():
    """Check the cut optima at a Bell input law with four distinct masses."""
    labels = range(4)
    bell = singlet_labelled_bell()
    sampling_law = tuple(Q(weight, 96) for weight in (11, 24, 27, 34))

    def pair_gain(a, b):
        m, n = sorted((sampling_law[a], sampling_law[b]))
        y = min(Q(1), 1 / (4 * n))
        return max(Q(0), y / 2 - m - n * y ** 2)

    pair_optima = tuple(sum(pair_gain(a, a ^ e) for a in labels if a < (a ^ e))
                        for e in (1, 2, 3))
    assert pair_optima == (Q(13, 96), Q(31, 288), Q(101, 1632))
    assert max(pair_optima) == pair_optima[0]

    # The dual constraints are the Schur complement tests for the three Bell partitions.
    dual = tuple(Q(weight, 96) for weight in (17, 24, 27, 34))
    assert all(d >= mu > 0 for d, mu in zip(dual, sampling_law))
    singleton_optimum = sum(dual) - 1
    assert singleton_optimum == Q(1, 16)
    for half in ({0, 1}, {0, 2}, {0, 3}):
        reciprocal_product = sum(1 / dual[a] for a in half)
        reciprocal_product *= sum(1 / dual[b] for b in labels if b not in half)
        assert reciprocal_product <= 64
        if half == {0, 3}:
            assert reciprocal_product == 64

    amplitudes = (12, 9, 8, 6)
    profile = tuple(Q(amplitude, 12) for amplitude in amplitudes)
    assert all(0 <= x <= 1 for x in profile)
    for a in labels:
        opposite = (profile[b] for b in labels if (a in {0, 3}) != (b in {0, 3}))
        assert dual[a] * profile[a] == sum(opposite) / 8
        assert (dual[a] - sampling_law[a]) * (1 - profile[a] ** 2) == 0

    def measure(axis, kraus, other_shift, target_probabilities):
        assert_trace_preserving(kraus)
        transition = tuple(tuple(weighted_trace(kraus, probe, effect, 16) for effect in bell)
                           for probe in bell)
        for a, row in enumerate(transition):
            expected = [Q(0)] * 4
            expected[a ^ axis] = target_probabilities[a]
            expected[a ^ other_shift] = 1 - target_probabilities[a]
            assert row == tuple(expected)
        left = signed_local_pauli_law(kraus, True)
        right = signed_local_pauli_law(kraus, False)
        assert all(sum(law) == 1 and min(law) >= 0 for law in (left, right))
        return bell_xor_law(transition, sampling_law)[axis], left, right

    pair_cut = {0, 1}
    in_pair = matrix_sum((1, bell[0]), (1, bell[1]))
    outside_pair = matrix_sum((1, bell[2]), (1, bell[3]))
    diagonal = matrix_sum(*zip(amplitudes, bell))
    target_probabilities = tuple(1 - x ** 2 for x in profile)
    for axis in (1, 2, 3):
        target_word = tensor(PAULI[axis], PAULI[0])
        other = matmul(tensor(PAULI[2], PAULI[axis]), in_pair)
        pair_kraus = ((Q(1, 16), matmul(target_word, outside_pair)), (Q(1, 16), other))
        observed, left, right = measure(axis, pair_kraus, axis ^ 2, (0, 0, 1, 1))
        bound = sum(min(left[i], right[i ^ axis]) for i in labels)
        assert bound == sum(left[i] if i in pair_cut else right[i ^ axis] for i in labels)
        assert (observed, bound, observed - bound) == (Q(61, 96), Q(1, 2), pair_optima[0])

        # Resolve the target sector into separate Bell projectors to keep all matrix entries integral.
        target = [(chance / 16, matmul(target_word, bell[a]))
                  for a, chance in enumerate(target_probabilities) if chance > 0]
        other_shift = axis ^ 3
        for label in labels:
            for cut in ({label}, set(labels) - {label}):
                free, = (i for i in labels if i not in cut and (i ^ 3) in cut)
                word = tensor(PAULI[free], PAULI[free ^ other_shift])
                kraus = (*target, (Q(1, 16 * 12 ** 2), matmul(word, diagonal)))
                observed, left, right = measure(axis, kraus, other_shift, target_probabilities)
                penalty = sum(left[i] if i in cut else right[i ^ axis] for i in labels)
                assert (observed, penalty, observed - penalty) == (
                    Q(17, 32), Q(15, 32), singleton_optimum)

    print("Nonsymmetric Bell calibration on all three axes. "
          "All 24 singleton and complementary cuts attain 17/32 - 15/32 = 1/16, "
          "certified by the dual. Two-label maximum 61/96 - 1/2 = 13/96.")


def main():
    certify_biased_bell_calibration_obstruction()
    certify_bell_gap_with_off_axis_weight()
    certify_sharp_singlet_bell_calibration_gap()
    certify_mixed_bell_calibration_gap()
    certify_nonsymmetric_bell_calibration_gap()
    certify_uniform_bell_input()
    certify_correlated_phase_bell_calibration()
    certify_fixed_replacement_channel()
    certify_signed_rotor_controls()
    certify_independent_purity()
    certify_skew_phase_channel()
    certify_werner_pair(*certify_rational_phase_preparation())
    triangle = ((5,0,0,0), (3,4,0,0), (3,0,4,0))
    h, spectrum = certify(triangle, Q(15,17), Q(15,17))
    assert hopf(act(h, ONE)) == I
    assert hopf(act(h, I)) == (0,Q(161,289),Q(240,289),0)
    assert spectrum == (Q(31,34), Q(1,34))
    certify_phase_moment(h, Q(15,17), Q(64,289))
    certify_echo(h, Q(15,17), Q(257,289))
    certify_pauli_control(h, Q(15,17), Q(257,289))

    # The right triangle with vertices 1, i, j attains the maximum echo gap.
    right_triangle = (ONE, I, J)
    right_holonomy = loop(*right_triangle)
    certify_echo(right_holonomy, Q(0), Q(1,2))
    certify_pauli_control(right_holonomy, Q(0), Q(1,2))

    # Rotate the entire triangle, keeping the Hopf pole fixed.
    # The angle is identical, but now the holonomy axis equals the pole.
    aligned, spectrum = certify(((5,0,0,0), (3,0,4,0), (3,0,0,4)), Q(15,17), Q(1))
    certify_phase_moment(aligned, Q(1), Q(0))
    assert spectrum == (1, 0)

    # A non-antipodal spherical triangle with D=0 and det G=16/225.
    # Its loop reverses the Hopf pole, so the averaged operation is not CP.
    half_turn = ((15,0,0,0), (9,12,0,0), (-10,-10,5,0))
    x, y, z = (Q(dot(half_turn[i], half_turn[(i+1)%3]),225) for i in range(3))
    assert min(x,y,z) > -1
    assert 1+x+y+z == 0
    assert 1+2*x*y*z-x*x-y*y-z*z == Q(16,225)
    reversed_axis, spectrum = certify(half_turn, Q(-1), Q(-1))
    certify_phase_moment(reversed_axis, Q(-1), Q(0))
    assert spectrum == (Q(-1,2), Q(1,2))


if __name__ == "__main__":
    main()
