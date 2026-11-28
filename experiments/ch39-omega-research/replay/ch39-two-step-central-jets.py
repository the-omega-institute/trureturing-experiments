"""Modular minors for the five-center, two-step Fourier jets. Requires NumPy and python-flint."""

from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial, prod

import numpy as np


def echelon(matrix, prime):
    matrix = np.asarray(matrix, dtype=np.int64) % prime
    rank = 0
    pivots = []
    for col in range(matrix.shape[1]):
        nonzero = np.flatnonzero(matrix[rank:, col])
        if not len(nonzero):
            continue
        pivot = rank + nonzero[0]
        matrix[[rank, pivot]] = matrix[[pivot, rank]]
        inverse = pow(int(matrix[rank, col]), -1, prime)
        row = matrix[rank] * inverse % prime
        matrix[rank] = row
        lower = matrix[rank + 1:]
        lower[:] = (lower - lower[:, col, None] * row) % prime
        pivots.append(col)
        rank += 1
    return matrix[:rank], pivots


def modular_rank(matrix, prime):
    _, pivots = echelon(matrix, prime)
    return len(pivots)


def modular_kernel(matrix, prime):
    rows, pivots = echelon(matrix, prime)
    free = [i for i in range(rows.shape[1]) if i not in pivots]
    basis = np.zeros((rows.shape[1], len(free)), dtype=np.int64)
    basis[free] = np.eye(len(free), dtype=np.int64)
    for row, pivot in reversed(list(zip(rows, pivots))):
        basis[pivot] = -(row @ basis) % prime
    return basis


def verify_quadratic_projection(prime):
    # Wedge with x removes all polynomial multiples of x. The finite grid
    # gives a lower bound on the rank of the corresponding polynomial map.
    x = np.array(list(product(range(-1, 3), repeat=4)), dtype=np.int64)
    tangent = np.column_stack((x, -x.sum(axis=1))) % prime
    inverse_five = pow(5, -1, prime)
    mean_square = (tangent**2).sum(axis=1) * inverse_five % prime
    square = (x**2 - mean_square[:, None]) % prime
    mean_cube = (tangent**3).sum(axis=1) * inverse_five % prime
    cube = (x**3 - mean_cube[:, None]) % prime

    def wedge(vector):
        return np.column_stack([
            (x[:, i]*vector[:, j] - x[:, j]*vector[:, i]) % prime
            for i, j in combinations(range(4), 2)
        ]).ravel()

    columns = []
    for term in (cube, mean_square[:, None]*x):
        for h, i, j in product(range(4), repeat=3):
            vector = np.zeros_like(x)
            vector[:, i] = x[:, h] * term[:, j]
            columns.append(wedge(vector))
    assert modular_rank(np.array(columns).T, prime) == 96
    for i in range(4):
        for j in range(i, 4):
            columns.append(wedge(x[:, i, None] * x[:, j, None] * square))
    assert modular_rank(np.array(columns).T, prime) == 105
    print(f"Prime {prime}: projected quartic span 96, with quadratic forms 105.")


def verify_paired_first_jet(prime):
    # Cubic frequency powers after eliminating the fifth tangent coordinate.
    coordinates = np.vstack((np.eye(4, dtype=int), -np.ones(4, dtype=int)))
    frequencies = list(coordinates) + [
        coordinates[i] + coordinates[j] for i, j in combinations(range(5), 2)
    ]
    cubics = list(combinations_with_replacement(range(4), 3))
    quadratics = list(combinations_with_replacement(range(4), 2))
    powers = np.array([
        [6 // prod(factorial(alpha.count(i)) for i in range(4))
         * prod(v[i] for i in alpha) for v in frequencies]
        for alpha in cubics
    ])
    blocks = np.kron(np.eye(4, dtype=int), powers)
    products = np.array([
        [tuple(sorted((j, *beta))) == alpha for beta in quadratics]
        for j in range(4) for alpha in cubics
    ])
    assert modular_rank(powers, prime) == 14
    assert modular_rank(np.column_stack((blocks, products)), prime) == 65
    print(f"Prime {prime}: paired cubic span 14, augmented vector rank 65.")


def verify_log_gradient_projections(prime):
    # Evaluate each projected x_j Q on an integer grid. Lower rank bounds
    # on these evaluations also hold for the polynomial coefficient maps.
    points = np.array([x for x in product(range(4), repeat=4) if sum(x) == 3])
    points = np.column_stack((points, -points.sum(axis=1)))
    quadratics = list(combinations_with_replacement(range(4), 2))
    quadratic_i, quadratic_j = np.transpose(quadratics)

    def values(perm):
        y = points[:, perm]
        square = y[:, quadratic_i] * y[:, quadratic_j]
        return (y[:, :4, None] * square[:, None, :]).reshape(-1, 10)

    alternators = []
    for triple in combinations(range(5), 3):
        projection = 0
        for image in permutations(triple):
            perm = list(range(5))
            for old, new in zip(triple, image):
                perm[old] = new
            inversions = sum(a > b for a, b in combinations(image, 2))
            projection = projection + (-1)**inversions * values(perm)
        alternators.append(projection)

    pair_operators = []
    for four in combinations(range(5), 4):
        i = four[0]
        for j in four[1:]:
            k, l = [t for t in four if t not in (i, j)]
            projection = 0
            for first, second, exchange in product(range(2), repeat=3):
                perm = list(range(5))
                if first:
                    perm[i], perm[j] = perm[j], perm[i]
                if second:
                    perm[k], perm[l] = perm[l], perm[k]
                if exchange:
                    perm[i], perm[k] = perm[k], perm[i]
                    perm[j], perm[l] = perm[l], perm[j]
                projection = projection + (-1)**(first + second) * values(perm)
            pair_operators.append(projection)

    assert modular_rank(np.vstack(alternators), prime) == 9
    assert modular_rank(np.vstack(pair_operators), prime) == 9
    print(f"Prime {prime}: triple and paired projections have ranks 9 and 9.")


def verify_affine_gradient_contrast(prime):
    # Integer evaluation minors for the two charged moment equations.
    x = np.array([v for v in product(range(5), repeat=4) if sum(v) == 4])
    tangent = np.column_stack((x, -x.sum(axis=1)))
    pairs = list(combinations(range(5), 2))
    frequencies = np.column_stack((tangent, 2*tangent,
                                   *[tangent[:, i] + tangent[:, j] for i, j in pairs]))
    charge_sums = np.array([[1]*5 + [0]*15, [0]*5 + [1]*15])
    assert modular_rank(np.vstack((charge_sums, frequencies, frequencies**3)), prime) == 20

    low = np.vstack((charge_sums, frequencies, frequencies**2))
    quartic = 5*frequencies**4
    sum_squares = (tangent**2).sum(axis=1)
    quartic[:, :5] += 6 * sum_squares[:, None] * tangent**2
    moments = np.kron(np.eye(4, dtype=int), np.vstack((low, quartic)))
    cubics = np.column_stack([
        x[:, i]*x[:, j]*x[:, k] for i, j, k in combinations_with_replacement(range(4), 3)
    ])
    radial = np.vstack([
        np.vstack((np.zeros((len(low), 20), dtype=int), -120*x[:, j, None]*cubics))
        for j in range(4)
    ])
    assert modular_rank(np.column_stack((moments, radial)), prime) == 99
    print(f"Prime {prime}: affine-gradient charged moment ranks 20 and 99.")


def verify_independent_gradient_example(prime, root, modes, imaginary, jets, contrast_rows):
    def inv(n):
        return pow(n, -1, prime)

    c = (root + inv(root))*inv(2) % prime
    eps = lam = inv(1000)
    phi = 1 + 2*c
    gamma = c*eps % prime
    nu = (125-c)*eps*inv(2) % prime
    d_coeff = -64-inv(4)+c*inv(2)
    unit = np.eye(5, dtype=int)
    index = {v: i for i, v in enumerate(modes)}

    def add(coeffs, v, real=0, imag=0):
        # Coefficients of Re(z^v) and Im(z^v), including their reversals.
        for sign in (1, -1):
            i = index[tuple(sign*v)]
            coeffs[i] = (coeffs[i] + (real-sign*imaginary*imag)*inv(2)) % prime

    b = np.zeros(len(modes), dtype=np.int64)
    b[index[(0,)*5]] = (1-c+d_coeff) % prime
    vector = np.zeros((5, len(modes)), dtype=np.int64)
    for j in range(5):
        v = unit[j]
        add(b, v, (1+c)*inv(5))
        add(b, 2*v, inv(20), nu*inv(5))
        add(vector[j], v, -gamma*(1+phi))
        for k in range(5):
            w = unit[k]
            add(b, v+w, -3*inv(100), (eps-nu)*inv(25))
            add(b, v-w, (-inv(2)-d_coeff)*inv(25))
            add(vector[j], v-w, gamma*phi*inv(5), inv(5))
            add(vector[j], v+w, gamma*inv(5))
        for k, sign in ((0, 1), (1, -1)):
            add(b, v-unit[k], real=sign*lam*inv(5))
            add(b, v+unit[k], imag=-sign*lam*eps*inv(5))
            add(vector[j], v+unit[k], real=sign*lam*eps)
            add(vector[j], v-unit[k], imag=sign*lam)
    vector = (vector-vector.sum(axis=0)*inv(5)) % prime
    centers = np.stack([jets[s][0] for s in range(-2, 3)])
    assert np.all(centers @ vector.T % prime == 0)
    cubic = contrast_rows(b, (1, 2, 3))
    assert np.all(cubic @ vector.T % prime == 0)
    fourth = contrast_rows(b, (0, 1, 2, 3, 4))
    # Rows are ordered by the center s=-1,+1 and then the 70 monomials.
    for side in np.split(fourth, 2):
        rank = modular_rank(np.vstack((centers, side)), prime)
        assert rank == 61
    print(f"Prime {prime}: distinct-mass cubic match, both separate quartic pair ranks 61.")


def verify_longitudinal_quadratics(prime, fixed, jets, index, free, gradient_columns):
    # Evaluate the ten transverse projections on both the raw quadratic
    # coefficient table and its 35-coordinate nonradial representative.
    exponents = [beta for beta in index if sum(beta) == 2]
    table_rows = []
    free_rows = []
    for pair in combinations(range(5), 2):
        w = [2-5*int(i in pair) for i in range(4)]
        values = {beta: prod(v**k for v, k in zip(w, beta)) for beta in exponents}
        evaluated = sum(val * jets[0][index[beta]] for beta, val in values.items())
        for k in range(1, 4):
            row = np.zeros(264, dtype=np.int64)
            row[:61] = -w[k] * evaluated
            row[k*61:(k+1)*61] = w[0] * evaluated
            table_rows.append(row)
            free_rows.append([(w[0]*(j == k)-w[k]*(j == 0))*values[beta]
                              for j, beta in free])
    allowed = modular_kernel(free_rows, prime)
    assert allowed.shape == (35, 5)
    augmented = np.vstack((fixed, table_rows))
    left = modular_kernel(augmented.T, prime).T
    assert left.shape == (75, 339)
    coord = {entry: i for i, entry in enumerate(free)}
    products = np.zeros((8, 339, 35), dtype=np.int64)
    for row_id, j, beta, k in gradient_columns:
        col = coord.get((j, beta))
        if col is not None:
            products[k, row_id, col] = 1
    # The 75 equations are now bilinear in five quadratic amplitudes and
    # eight relative gradients. Multiply each row by each amplitude.
    blocks = (left @ products @ allowed % prime).transpose(2, 1, 0)
    monomials = list(combinations_with_replacement(range(5), 2))
    matrix = np.zeros((375, 120), dtype=np.int64)
    for i in range(5):
        for j, block in enumerate(blocks):
            k = monomials.index(tuple(sorted((i, j))))
            matrix[75*i:75*(i+1), 8*k:8*(k+1)] += block
    assert modular_rank(matrix, prime) == 120


def quartic_slice_test(matrix, quartics, axes, prime):
    # A possible point would give a nonzero column with blocks a^alpha q
    # in the quartic coefficient kernel. Extracting cubics in two different
    # orders must agree for such a column.
    from flint import nmod_mat

    source = nmod_mat(matrix.tolist(), prime)
    kernel, dimension = source.nullspace()
    assert (source.nrows(), source.ncols(), dimension) == (3780, 4410, 630)
    basis = np.array([[int(kernel[i, j]) for j in range(dimension)]
                      for i in range(source.ncols())], dtype=np.int64)
    basis = basis.reshape(len(quartics), 35, dimension)
    del kernel, source
    cubics = list(combinations_with_replacement(axes, 3))
    indices = {alpha: i for i, alpha in enumerate(quartics)}
    extracts = []
    for k in axes:
        rows = [indices[tuple(sorted((*beta, k)))] for beta in cubics]
        extracts.append(basis[rows].reshape(-1, dimension))
    last = nmod_mat(extracts[-1].T.tolist(), prime)
    reduced, rank = last.rref()
    assert rank == dimension
    pivot = [next(j for j in range(reduced.ncols()) if reduced[i, j]) for i in range(rank)]
    last = last.transpose()
    inverse = nmod_mat(extracts[-1][pivot].tolist(), prime).inv()
    defects = []
    shifts = []
    for block in extracts[:-1]:
        shift = inverse * nmod_mat(block[pivot].tolist(), prime)
        defects.append(np.array((nmod_mat(block.tolist(), prime)-last*shift).tolist(), dtype=np.int64))
        shifts.append(shift)
    commutator = nmod_mat(extracts[1].tolist(), prime)*shifts[0]
    commutator -= nmod_mat(extracts[0].tolist(), prime)*shifts[1]
    defects.append(np.array(commutator.tolist(), dtype=np.int64))
    assert nmod_mat(np.vstack(defects).tolist(), prime).rank() == dimension


def consistency_coefficients(prime, defects, transfers, degree):
    axes = range(len(transfers))
    height = defects[0,].shape[0]
    terms = list(combinations_with_replacement(axes, degree))
    indices = {alpha: j for j, alpha in enumerate(terms)}
    row_count = height*sum(len(list(combinations_with_replacement(axes, j))) for j in range(degree))
    matrix = np.zeros((row_count, 35*len(terms)), dtype=np.int64)
    start = 0
    for d in range(1, degree+1):
        for beta in combinations_with_replacement(axes, degree-d):
            for alpha, block in defects.items():
                j = indices[tuple(sorted((*alpha, *beta)))]
                matrix[start:start+height, 35*j:35*(j+1)] = block
            start += height
        if d < degree:
            higher = {}
            for alpha, block in defects.items():
                for i, transfer in enumerate(transfers):
                    key = tuple(sorted((*alpha, i)))
                    higher[key] = (higher.get(key, 0) + block @ transfer) % prime
            defects = higher
    assert start == row_count
    return matrix, terms, axes


def verify_observable_slice(prime, masses, left, solve, extract, gradient_columns, coords):
    # Rows of P K^j for j=0,...,3, multiplied to common degree four.
    if masses == (2, 2):
        directions = [(7, 13, -20, 13, -1, 1, 5, -9), (20, -18, -9, -5, 3, -4, -15, -19),
                      (-20, -19, -14, 20, -13, 6, 10, -11), (-9, -3, -10, 19, -13, 16, 12, 14)]
    elif masses == (2, 1):
        directions = [(16, 15, 13, 15, -18, 13, 18, -10), (-14, -17, 12, 18, 4, 5, 12, -20),
                      (14, 17, -15, 20, 14, -9, -1, 13), (16, -17, 6, -3, -6, 13, 8, -4),
                      (16, 1, 14, -16, 17, 13, 1, 0), (-8, -10, -9, 11, -5, 20, -5, 2)]
    else:
        directions = [(-15, -15, 12, 0, 4, 4, 9, -19), (-1, -14, -4, 18, 2, -18, 2, -15),
                      (10, 18, 20, 5, 15, -5, -15, 0), (-2, 7, 20, -9, 15, -15, -6, 12),
                      (-10, 7, -2, 1, 18, 13, 14, 2), (20, 20, -15, -12, -8, 2, 13, -1)]
    assert modular_rank(directions, prime) == len(directions)
    defects = {}
    transfers = []
    for i, direction in enumerate(directions):
        products = np.zeros((309, 35), dtype=np.int64)
        for row, component, beta, k in gradient_columns:
            col = coords.get((component, beta))
            if col is not None:
                products[row, col] = direction[k]
        defects[i,] = left @ products % prime
        transfers.append(extract @ solve(products) % prime)
    matrix, quartics, axes = consistency_coefficients(prime, defects, transfers, 4)
    if len(directions) == 4:
        assert modular_rank(matrix, prime) == 1225
    else:
        quartic_slice_test(matrix, quartics, axes, prime)
    print(f"Prime {prime}, masses {masses}: the {len(directions)}-coordinate slice is excluded.")


def verify_equal_mass_differences(prime, fixed, extract, gradient_columns, coords):
    from flint import nmod_mat

    # Fourier inversion reverses the lexicographic mode order. The even
    # kinetic coefficients come in pairs and the zero mode stands alone.
    even = np.zeros((264, 134), dtype=np.int64)
    for j in range(4):
        for k in range(31):
            even[61*j+k, 31*j+k] = 1
            even[61*j+60-k, 31*j+k] = 1
    # Cubic residuals use H_s x, so even parity exchanges H_+ with -H_-.
    even[244:254, 124:] = np.eye(10, dtype=np.int64)
    even[254:, 124:] = -np.eye(10, dtype=np.int64)
    system = fixed @ even % prime
    rows = echelon(system.T, prime)[1]
    assert len(rows) == 134
    inverse = np.array(nmod_mat(system[rows].tolist(), prime).inv().tolist(), dtype=np.int64)
    left = modular_kernel(system.T, prime).T
    difference = np.zeros((4, 309, 35), dtype=np.int64)
    for row, component, beta, k in gradient_columns:
        col = coords.get((component, beta))
        if col is not None:
            difference[k % 4, row, col] = 1 if k < 4 else -1
    quotient = left @ difference % prime
    # Use the same 15 independent rows of the quotient for all four variables.
    independent = echelon(quotient.transpose(1, 0, 2).reshape(left.shape[0], -1).T, prime)[1]
    assert len(independent) == 15
    quotient = quotient[:, independent]
    reduced = (extract @ even % prime) @ (inverse @ difference[:, rows] % prime) % prime
    if prime == 101:
        directions = [(1, 2, 3, 4), (2, -3, 2, 1), (-2, 4, 1, -3)]
    else:
        directions = [(-5, -6, 4, 0), (1, 2, 3, -7), (0, -5, -1, 6)]
    assert modular_rank(directions, prime) == 3
    defects = {(i,): np.einsum('j,jkl->kl', v, quotient) % prime for i, v in enumerate(directions)}
    transfers = np.einsum('ij,jkl->ikl', directions, reduced) % prime
    coefficients, _, _ = consistency_coefficients(prime, defects, transfers, 11)
    assert coefficients.shape == (4290, 2730)
    assert nmod_mat(coefficients.tolist(), prime).rank() == 2730
    print(f"Prime {prime}: equal-outer-mass difference plane rank 2730.")


def verify_gradient_magnitudes(prime, masses, fixed, jets, index, free, gradient_columns):
    # Test a mass-affine gradient ray in the first residual coordinate.
    direction = [masses[0]-1, 0, 0, 0, masses[1]-1, 0, 0, 0]
    products = np.zeros((309, 35), dtype=np.int64)
    coords = {entry: j for j, entry in enumerate(free)}
    for row, component, beta, k in gradient_columns:
        col = coords.get((component, beta))
        if col is not None:
            products[row, col] = direction[k]
    # Each free coefficient of S_j minus x_j times the unique radial correction.
    extract = np.zeros((35, 264), dtype=np.int64)
    for row, (j, beta) in enumerate(free):
        extract[row, 61*j:61*(j+1)] = jets[0][index[beta]]
        if beta[j]:
            radial = list(beta)
            radial[j] -= 1
            radial[0] += 1
            extract[row, :61] -= jets[0][index[tuple(radial)]]
    if masses == (2, 2):
        verify_equal_mass_differences(prime, fixed, extract, gradient_columns, coords)
    pivot_rows = echelon(fixed.T, prime)[1]
    square = fixed[pivot_rows]
    inverse = -modular_kernel(np.hstack((square, np.eye(264, dtype=np.int64))), prime)[:264]

    def solve(rhs):
        return inverse @ rhs[pivot_rows] % prime

    solved = solve(products)
    assert np.all((square @ solved-products[pivot_rows]) % prime == 0)
    defect = (fixed @ solved-products) % prime
    transfer = extract @ solved % prime
    assert modular_rank(defect, prime) == 30
    if masses != (2, 2):
        assert modular_rank(np.vstack((defect, defect @ transfer % prime)), prime) == 35
    for scale in (0, 1, 2):
        # The factor i in the gradient can be absorbed into the complex scale.
        full = fixed-scale*products @ extract
        reduced = np.vstack((np.eye(35, dtype=np.int64)-scale*transfer, scale*defect))
        assert 264-modular_rank(full, prime) == 35-modular_rank(reduced, prime)
    verify_observable_slice(prime, masses, modular_kernel(fixed.T, prime).T,
                            solve, extract, gradient_columns, coords)


def verify_projective_gradients(prime, masses, constant, jets, index, quadratic_terms, gradient_columns):
    heavy = np.zeros((9, 264), dtype=np.int64)
    for j in range(4):
        for i, s in enumerate((-2, 2)):
            heavy[2*j+i, 61*j:61*(j+1)] = jets[s][0]
    heavy[-1, :61] = jets[0][index[(0, 2, 0, 0)]]
    fixed = np.vstack((constant[:, :-1], heavy))
    verify_longitudinal_quadratics(prime, fixed, jets, index, quadratic_terms, gradient_columns)
    verify_gradient_magnitudes(prime, masses, fixed, jets, index, quadratic_terms, gradient_columns)
    left = modular_kernel(fixed.T, prime).T
    assert left.shape == (45, 309)

    # Remove x times a linear form using the four radial pivot coordinates
    # of component one. Its x_2^2 coefficient fixes the remaining known lift.
    free = {(j, beta): i for i, (j, beta) in enumerate(quadratic_terms)}
    directions = ((1, -4, -3, -1, -2, -4, 0, 0),
                  (4, 0, 2, 2, 1, -2, -3, 1),
                  (0, 1, -4, -4, 2, -4, 0, -1))
    pencil = []
    for pair in directions:
        products = np.zeros((309, 35), dtype=np.int64)
        for row_id, j, beta, k in gradient_columns:
            col = free.get((j, beta))
            if col is not None:
                products[row_id, col] = pair[k]
        pencil.append(left @ products % prime)

    sextics = list(combinations_with_replacement(range(3), 6))
    septics = list(combinations_with_replacement(range(3), 7))
    septic_index = {alpha: i for i, alpha in enumerate(septics)}
    macaulay = np.zeros((45*len(sextics), 35*len(septics)), dtype=np.int64)
    for i, alpha in enumerate(sextics):
        for k, block in enumerate(pencil):
            j = septic_index[tuple(sorted((*alpha, k)))]
            macaulay[45*i:45*(i+1), 35*j:35*(j+1)] = block
    assert macaulay.shape == (1260, 1260)
    assert modular_rank(macaulay, prime) == 1260


def verify_cubic_gradient_rank(prime, powers, jets, imaginary):
    # Unknowns are four full scalar frequency tables, a quadratic at each
    # outer center and a common velocity scale. Degrees above three are unused.
    basis = [a for a in powers if sum(a) <= 3]
    index = {a: i for i, a in enumerate(basis)}
    quadratics = [a for a in basis if sum(a) == 2]
    covectors = [(1, 2, 3, 4), (3, 4, 1, 2)]
    free = [(j, beta) for j in range(4) for beta in quadratics
            if j != 0 or (beta[0] == 0 and beta != (0, 2, 0, 0))]
    for masses in ((2, 3), (2, 2), (1, 2), (2, 1)):
        rows = []
        corrections = []
        gradient_columns = []
        for j in range(4):
            block = slice(61*j, 61*(j+1))
            for i, alpha in enumerate(basis[:5]):
                row = np.zeros(265, dtype=np.int64)
                row[block] = jets[0][i]
                row[-1] = -alpha[j]
                rows.append(row)
            for side, (s, mass, covector) in enumerate(zip((1, -1), masses, covectors)):
                for i, alpha in enumerate(basis):
                    row = np.zeros(265, dtype=np.int64)
                    row[block] = jets[s][i] - mass*jets[0][i]
                    for k in range(4):
                        if alpha[k]:
                            beta = tuple(a-int(h == k) for h, a in enumerate(alpha))
                            corrections.append((len(rows), block, imaginary*covector[k],
                                                jets[0][index[beta]]))
                            if beta in quadratics:
                                gradient_columns.append((len(rows), j, beta, 4*side+k))
                                if j == k:
                                    row[244 + 10*side + quadratics.index(beta)] = -1
                    rows.append(row)
        constant = np.stack(rows)
        matrix = constant.copy()
        for row_id, block, weight, lower in corrections:
            matrix[row_id, block] -= weight*lower
        assert matrix.shape == (300, 265)
        assert modular_rank(matrix, prime) == 263
        verify_projective_gradients(prime, masses, constant, jets, index, free, gradient_columns)
    print(f"Prime {prime}: cubic rank 263 for distinct masses and all three repeated-pair strata.")
    print(f"Prime {prime}: projective gradient plane rank 1260 on all four mass strata.")
    print(f"Prime {prime}: longitudinal quadratic coefficient rank 120 on all four mass strata.")


def verify_mass_preserving_direction(prime, root, modes, powers, exponential):
    # Jets use x=ik. Specialize i and the fifth root in the same finite field.
    imaginary = next(j for j in range(2, prime) if (j*j + 1) % prime == 0)
    table = np.array([exponential[v] for v in modes]).T
    phases = {s: np.array([pow(root, s*sum(v), prime) for v in modes])
              for s in range(-2, 3)}
    jets = {s: table * phase % prime for s, phase in phases.items()}
    index = {a: i for i, a in enumerate(powers)}
    splits = []
    for alpha in powers:
        terms = []
        for i, beta in enumerate(powers):
            gamma = tuple(a-b for a, b in zip(alpha, beta))
            if min(gamma) >= 0:
                terms.append((i, index[gamma]))
        splits.append(terms)

    def coefficients(j, k):
        g = np.zeros(len(modes), dtype=np.int64)
        for place, sign in ((j, 1), (k, -1)):
            v = tuple(int(i == place) for i in range(5))
            g[modes.index(v)] = sign * (1-imaginary)
            g[modes.index(tuple(-x for x in v))] = sign * (1+imaginary)
        return g

    def contrast_rows(g, orders):
        direction = {s: jets[s] @ g % prime for s in (-1, 0, 1)}
        return np.array([
            sum(direction[0][i] * jets[s][k] - direction[s][i] * jets[0][k]
                for i, k in terms) % prime
            for s in (-1, 1) for alpha, terms in zip(powers, splits) if sum(alpha) in orders
        ])

    verify_cubic_gradient_rank(prime, powers, jets, imaginary)
    verify_independent_gradient_example(prime, root, modes, imaginary, jets, contrast_rows)
    centers = [phases[s] for s in range(-2, 3)]
    slopes = [jets[s][j] for s in (-1, 0, 1) for j in range(1, 5)]
    assert modular_rank(centers + slopes, prime) == 17
    g = coefficients(0, 1)
    matrix = np.vstack((centers, contrast_rows(g, (1, 2, 3, 4))))
    assert np.all(matrix @ g % prime == 0)
    assert modular_rank(matrix, prime) == 60
    print(f"Prime {prime}: center and slope rank 17, direction kernel dimension one.")

    # After the linear velocity vanishes, cubics force the quadratic jets
    # into the same known ratios at all three centers.
    beta = {s: ((1-imaginary)*pow(root, s, prime) - (1+imaginary)*pow(root, -s, prime)) % prime
            for s in (-1, 0, 1)}
    quadratic = [(beta[0]*jets[s][i] - beta[s]*jets[0][i]) % prime
                 for s in (-1, 1) for i, alpha in enumerate(powers) if sum(alpha) == 2]
    kernel = modular_kernel(centers + slopes + quadratic, prime)
    assert kernel.shape == (61, 24)
    assert np.all(np.array(centers + slopes + quadratic) @ kernel % prime == 0)

    family = [contrast_rows(coefficients(j, 4), (4,)) @ kernel % prime for j in range(4)]
    pairs = list(combinations_with_replacement(range(4), 2))
    lifted = np.zeros((280, 240), dtype=np.int64)
    for j, k in product(range(4), repeat=2):
        block = pairs.index(tuple(sorted((j, k))))
        lifted[70*j:70*(j+1), 24*block:24*(block+1)] = family[k]
    assert modular_rank(lifted, prime) == 240
    print(f"Prime {prime}: four-direction quadratic coefficient rank 240 of 240.")


def verify(prime, root):
    assert root != 1 and pow(root, 5, prime) == 1
    modes = [v for v in product(range(-2, 3), repeat=5) if sum(map(abs, v)) <= 2]
    powers = sorted((a for a in product(range(5), repeat=4) if sum(a) <= 4),
                    key=lambda a: (sum(a), a))
    degrees = np.array([sum(a) for a in powers])
    denominators = [pow(prod(map(factorial, a)), -1, prime) for a in powers]
    exponential = {}
    for v in modes:
        frequency = [n - v[4] for n in v[:4]]
        exponential[v] = np.array([
            prod(n**j for n, j in zip(frequency, a)) * denominator % prime
            for a, denominator in zip(powers, denominators)
        ])
    if prime % 4 == 1:
        verify_mass_preserving_direction(prime, root, modes, powers, exponential)
    charges = np.array([sum(v) for v in modes])
    assert (len(modes), int(np.sum(charges == 0))) == (61, 21)
    differences = []
    for s in (-1, 1):
        rows = [e * (pow(root, s * sum(v), prime) - 1) for v, e in exponential.items()]
        differences.append(np.array(rows).T[degrees <= 3])
    assert modular_rank(np.vstack(differences), prime) == 40

    # Given equal scalar values and gradients, the common linear cone is x
    # after an invertible output change. Terms through degree three then
    # depend linearly on the charged vector and scalar coefficients.
    charged = charges != 0
    cubic = np.vstack(differences)[:, charged]
    low = degrees[degrees <= 3]
    quadratic = cubic[np.tile(low <= 2, 2)]
    first = cubic[np.tile(low <= 1, 2)]
    assert modular_rank(quadratic, prime) == 30
    low_index = {a: i for i, a in enumerate(powers) if sum(a) <= 3}
    block_height = len(low)
    constraints = np.zeros((4 * len(cubic) + len(first), 200), dtype=np.int64)
    constraints[4 * len(cubic):, 160:] = first
    for j in range(4):
        start = j * len(cubic)
        constraints[start:start + len(cubic), j*40:(j+1)*40] = cubic
        for alpha, i in low_index.items():
            if alpha[j] == 0:
                continue
            beta = tuple(a - int(k == j) for k, a in enumerate(alpha))
            for block in range(2):
                offset = block * block_height
                constraints[start + offset + i, 160:] = -cubic[offset + low_index[beta]]
    assert modular_rank(constraints, prime) == 190

    # Each column is a pair of light-center differences, with four output coordinates.
    def column():
        return np.zeros((2, 4, len(powers)), dtype=np.int64)

    columns = []
    for q in (-2, -1, 1, 2):
        group = [v for v in modes if sum(v) == q]
        base = exponential[group[0]]
        for v in group[1:]:
            for j in range(4):
                values = column()
                for block, s in enumerate((-1, 1)):
                    values[block, j] = (pow(root, s*q, prime) - 1) * (exponential[v] - base)
                columns.append(values)
    assert len(columns) == 144

    # R = 10 i Y is the central kinetic jet at which we exhibit a full-rank minor.
    source = np.zeros((4, len(powers)), dtype=np.int64)
    for j, l in product(range(4), range(5)):
        v = tuple(int(i == j) - int(i == l) for i in range(5))
        source[j] += exponential[v] - exponential[tuple(-i for i in v)]
    index = {a: i for i, a in enumerate(powers)}
    for block in range(2):
        for beta in (a for a in powers if sum(a) <= 3):
            values = column()
            for i, alpha in enumerate(powers):
                delta = tuple(a-b for a, b in zip(alpha, beta))
                if min(delta) >= 0:
                    values[block, :, i] = -source[:, index[delta]]
            columns.append(values)
    positive_degrees = np.array(columns)[:, :, :, degrees > 0]
    matrix = positive_degrees.reshape(len(columns), -1).T
    assert matrix.shape == (552, 214)
    assert modular_rank(matrix, prime) == 214
    print(f"Prime {prime}, root {root}: scalar rank 40, equal first jets rank 190, kinetic and amplitude rank 214.")


if __name__ == "__main__":
    for p, zeta in [(31, 2), (101, 95), (181, 42)]:
        verify(p, zeta)
        verify_quadratic_projection(p)
        verify_paired_first_jet(p)
        verify_log_gradient_projections(p)
        verify_affine_gradient_contrast(p)
