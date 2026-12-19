"""Exact commutant and CHSH certificates on three, five and six spin-half cells."""

import argparse
from fractions import Fraction as Q
from functools import reduce
from itertools import combinations, permutations, product
import json
from math import comb
from operator import add
from pathlib import Path
from runpy import run_path


PINCHING = Path("experiments/quantum-geometry/fixed-pinching-lorentz-covariance")
SLOTS = tuple(range(8))
SETTINGS = tuple(product(range(2), repeat=2))
OUTCOMES = tuple(product((1, -1), repeat=2))
CHSH_SIGNS = (1, 1, 1, -1)


def combine(*terms):
    first = terms[0][1]
    return tuple(
        tuple(reduce(add, (matrix[i][j].scale(weight) for weight, matrix in terms))
              for j in range(len(first[0])))
        for i in range(len(first))
    )


def tensor(left, right):
    return tuple(tuple(a * b for a in row for b in other)
                 for row in left for other in right)


def elimination(rows):
    """Return pivot row labels, pivot columns, and the determinant in that order."""
    data = [list(map(Q, row)) for row in rows]
    labels = list(range(len(data)))
    pivots = []
    determinant = Q(1)
    for col in range(len(data[0])):
        rank = len(pivots)
        pivot = next((i for i in range(rank, len(data)) if data[i][col]), None)
        if pivot is None:
            continue
        data[rank], data[pivot] = data[pivot], data[rank]
        labels[rank], labels[pivot] = labels[pivot], labels[rank]
        value = data[rank][col]
        pivots.append(col)
        determinant *= value
        for row in data[rank + 1:]:
            if row[col]:
                factor = row[col] / value
                for j in range(col, len(row)):
                    row[j] -= factor * data[rank][j]
    return labels[:len(pivots)], pivots, determinant


def constraint_rows(generators):
    # Entry (i,j) of [G,E_kl] is G_ik δ_lj - δ_ik G_lj.
    return [
        [(g[i][k].re if l == j else 0) - (g[l][j].re if i == k else 0)
         for k, l in product(SLOTS, repeat=2)]
        for g in generators for i, j in product(SLOTS, repeat=2)
    ]


def accepted_source(pauli, herald, bell):
    """Return the unnormalized terminal state of one fixed herald branch."""
    gaussian = pauli["Gaussian"]
    multiply, adjoint = (pauli[key] for key in ("multiply", "adjoint"))
    alice_real = ((1, 0), (0, 0), (0, 1), (0, 0), (0, 0))
    alice_imag = ((0, 0), (1, 0), (0, 0), (0, 1), (0, 0))
    bob_real = ((0, 1), (0, 0), (1, 0), (0, 0), (0, 0))
    bob_imag = ((0, 0), (0, 1), (0, 0), (-1, 0), (0, 0))
    for real, imag in ((alice_real, alice_imag), (bob_real, bob_imag)):
        assert herald["gram"](real, imag) == [[(2, 0), (0, 0)], [(0, 0), (2, 0)]]
    gram = herald["filtered_gram"](alice_real, alice_imag, bob_real, bob_imag)
    # Divide by 25 for the source trace and by 4 for the two filter normalizations.
    singlet = tuple(tuple(gaussian(Q(re, 100), Q(im, 100)) for re, im in row) for row in gram)
    w = (0, 1, -1, 0)
    assert singlet == tuple(tuple(gaussian(Q(2 * a * b, 25)) for b in w) for a in w)

    marginal = (Q(83, 150), Q(9, 50), Q(9, 50), Q(13, 150))
    joint = [[Q(0) for _ in marginal] for _ in marginal]
    for g in range(1, 4):
        joint[0][g] = joint[g][0] = Q(1, 32)
    for g, mass in enumerate(marginal):
        joint[g][g] = mass - sum(joint[g])
    weights, _, _, born, score = bell["pauli_readout"](joint, marginal)
    assert weights == [Q(13, 16), Q(1, 16), Q(1, 16), Q(1, 16)]

    identity = pauli["IDENTITY"]
    spectator = tuple(tuple(entry.scale(Q(1, 2)) for entry in row) for row in identity)
    errors = (identity, *pauli["PAULI"])
    terms = []
    for a, b in product(range(4), repeat=2):
        error = tensor(errors[a], errors[b])
        output = multiply(multiply(error, singlet), adjoint(error))
        terms.append((joint[a][b], tensor(output, spectator)))
    return combine(*terms), weights, tuple(born), score


def certify_five_spin(pauli, accepted, mass, source_rows, alice_axes, bob_axes):
    """Replay the shared spin-3/2 encoding in computational weight blocks."""
    gaussian, zero, one, imaginary = (pauli[key] for key in ("Gaussian", "ZERO", "ONE", "I"))
    multiply, adjoint = (pauli[key] for key in ("multiply", "adjoint"))
    identity2 = pauli["IDENTITY"]
    identity4 = tensor(identity2, identity2)
    alice_pauli = tuple(tensor(p, identity2) for p in pauli["PAULI"])
    bob_pauli = tuple(tensor(identity2, p) for p in pauli["PAULI"])

    def comm(left, right):
        return combine((1, multiply(left, right)), (-1, multiply(right, left)))

    def trace(matrix):
        value = sum((row[i] for i, row in enumerate(matrix)), zero)
        assert value.im == 0
        return value.re

    # Bit masks are ordered by site, with site one the most significant bit.
    sites = (16, 8, 4, 2, 1)
    weights = tuple(tuple(mask for mask in range(32) if mask.bit_count() == w)
                    for w in range(6))
    raw = ((1, 1, -1, -1, 0), (1, -1, 1, -1, 0),
           (1, -1, -1, 1, 0), (1, 1, 1, 1, -4))
    scales = (gaussian(Q(1, 2)),) * 3 + (gaussian(Q(1, 10), Q(1, 5)),)
    # V_k = J_-^k V_0 / k!. A row sums the highest-weight coefficients
    # at the occupied sites. We include zero columns at the two end weights.
    vectors = tuple(tuple(
        tuple(scale.scale(sum(c for site, c in zip(sites, column) if mask & site))
              for scale, column in zip(scales, raw)) for mask in masks)
        for masks in weights)
    norms = (0, *(comb(3, k) for k in range(4)), 0)
    lowering = tuple(tuple(tuple(one if (a & b) == b else zero for b in source)
                           for a in target) for source, target in zip(weights, weights[1:]))
    assert all(multiply(adjoint(v), v) == combine((d, identity4))
               for v, d in zip(vectors, norms))
    for w, step in enumerate(lowering):
        assert multiply(step, vectors[w]) == combine((w, vectors[w + 1]))
        assert multiply(adjoint(step), vectors[w + 1]) == combine((4 - w, vectors[w]))

    # Trace out the root source's spectator. Keep the unnormalized flag mass.
    logical_source = tuple(tuple(sum((accepted[2 * i + s][2 * j + s] for s in range(2)), zero)
                                 for j in range(4)) for i in range(4))
    werner = combine((Q(1, 4), identity4),
                     *((Q(-3, 16), multiply(a, b)) for a, b in zip(alice_pauli, bob_pauli)))
    assert trace(logical_source) == mass and logical_source == combine((mass, werner))
    logical_settings = tuple(combine(*zip(axis, axes)) for menu, axes in
                             ((alice_axes, alice_pauli), (bob_axes, bob_pauli)) for axis in menu)
    defect_a = tuple(tuple((imaginary * entry).scale(2) for entry in row) for row in alice_pauli[2])
    defect_b = tuple(tuple((imaginary * entry).scale(Q(-48, 25)) for entry in row)
                     for row in bob_pauli[2])

    projectors, readouts, accepted_blocks, input_blocks = [], [], [], []
    born = [[Q(0)] * len(OUTCOMES) for _ in SETTINGS]
    essential_support = [set() for _ in logical_settings]
    for w, (masks, v, d) in enumerate(zip(weights, vectors, norms)):
        identity = tuple(tuple(one if a == b else zero for b in masks) for a in masks)
        null = combine((0, identity))

        def lift(matrix):
            if d == 0:
                return null
            return combine((Q(1, d), multiply(multiply(v, matrix), adjoint(v))))

        code = lift(identity4)
        remainder = combine((1, identity), (-1, code))
        projectors.append(code)
        assert adjoint(code) == code and multiply(code, code) == code
        assert trace(code) == (4 if d else 0)
        signed = tuple(combine((1, lift(obs)), (1, remainder)) for obs in logical_settings)
        readouts.append(signed)
        assert all(adjoint(obs) == obs and multiply(obs, obs) == identity
                   and comm(obs, code) == null for obs in signed)
        assert all(comm(a, b) == null for a, b in product(signed[:2], signed[2:]))
        assert comm(*signed[:2]) == lift(defect_a)
        assert comm(*signed[2:]) == lift(defect_b)
        if w == 1:
            for support, obs in zip(essential_support, signed):
                support.update(site for site in sites if any(
                    (a ^ b) & site and obs[i][j] != zero
                    for i, a in enumerate(masks) for j, b in enumerate(masks)))

        # The channel appends the maximally mixed spin carrier (one part per weight).
        encoded = combine((Q(1, 4), lift(logical_source)))
        accepted_blocks.append(encoded)
        assert multiply(multiply(code, encoded), code) == encoded
        assert all(trace(multiply(encoded, obs)) == 0 for obs in signed)
        # The symmetric weight line implements the rejected branch of a sector herald.
        symmetric = tuple(tuple(one.scale(Q(1, len(masks))) for _ in masks) for _ in masks)
        assert multiply(code, symmetric) == null
        incoming = combine((1, encoded), ((1 - mass) / 6, symmetric))
        input_blocks.append(incoming)
        assert multiply(multiply(code, incoming), code) == encoded
        assert multiply(multiply(remainder, incoming), remainder) == combine(((1 - mass) / 6, symmetric))

        for row, (x, y) in zip(born, SETTINGS):
            effects = []
            for index, (a, b) in enumerate(OUTCOMES):
                ea = combine((Q(1, 2), identity), (Q(a, 2), signed[x]))
                eb = combine((Q(1, 2), identity), (Q(b, 2), signed[2 + y]))
                joint = multiply(ea, eb)
                effects.append(joint)
                assert adjoint(joint) == joint and multiply(joint, joint) == joint
                accepted_joint = multiply(code, joint)
                assert accepted_joint == multiply(multiply(code, ea), multiply(code, eb))
                assert trace(accepted_joint) == bool(d)
                assert joint == combine((1, accepted_joint), (int(a == b == 1), remainder))
                row[index] += trace(multiply(encoded, joint))
            assert combine(*((1, effect) for effect in effects)) == identity

    # Weight blocks commute with collective Z. These are the full J_- block
    # equations, including the edges to the weights outside the code. Taking
    # adjoints proves the J_+ equations because the operators are Hermitian.
    for blocks in (projectors, accepted_blocks, input_blocks, *zip(*readouts)):
        assert all(adjoint(block) == block for block in blocks)
        assert all(multiply(step, left) == multiply(right, step)
                   for step, left, right in zip(lowering, blocks, blocks[1:]))
    assert all(support == set(sites) for support in essential_support)
    assert sum(map(trace, projectors)) == 16
    assert sum(map(trace, accepted_blocks)) == mass and sum(map(trace, input_blocks)) == 1
    assert tuple(map(tuple, born)) == source_rows
    correlators = [sum(a * b * probability for (a, b), probability in zip(OUTCOMES, row)) / mass
                   for row in born]
    score = sum(sign * value for sign, value in zip(CHSH_SIGNS, correlators))
    assert score == Q(21, 10)
    return {
        "physical_dimension": 32,
        "spin": "3/2",
        "code_rank": 16,
        "ladder_norm_squares": list(norms[1:-1]),
        "collective_generator_commutators": "zero",
        "cross_setting_commutators": "zero",
        "intra_wing_commutators": ["2i L(Z tensor I)", "-48i/25 L(I tensor Z)"],
        "sites_used_by_each_setting": list(range(1, 6)),
        "off_code_signed_settings": "+I",
        "full_joint_effect_ranks": [20, 4, 4, 4],
        "p_H": str(mass),
        "p_reject": str(1 - mass),
        "joint_born_rows": [list(map(str, row)) for row in born],
        "conditional_born_rows": [[str(p / mass) for p in row] for row in born],
        "conditional_chsh": str(score),
        "weighted_chsh": str(mass * score),
    }


def rational_sum(*terms):
    weights, matrices = zip(*terms)
    return tuple(tuple(sum(weight * entry for weight, entry in zip(weights, entries))
                       for entries in zip(*rows))
                 for rows in zip(*matrices))


def rational_product(left, right):
    # The site permutations and all derived operators preserve Hamming weight.
    # Skip zero entries so the physical 64 by 64 replay stays small.
    sparse_right = [tuple((j, entry) for j, entry in enumerate(row) if entry)
                    for row in right]
    rows = []
    for left_row in left:
        row = [0] * len(right[0])
        for i, factor in enumerate(left_row):
            if factor:
                for j, entry in sparse_right[i]:
                    row[j] += factor * entry
        rows.append(tuple(row))
    return tuple(rows)


def rational_identity(size):
    return tuple(tuple(int(i == j) for j in range(size)) for i in range(size))


def rational_trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def verify_projectors(projectors, identity):
    assert rational_sum(*((1, p) for p in projectors)) == identity
    zero = rational_sum((0, identity))
    for i, left in enumerate(projectors):
        assert left == tuple(zip(*left))
        for j, right in enumerate(projectors):
            assert rational_product(left, right) == (left if i == j else zero)


def collective_generators(cells):
    size = 1 << cells
    gx = tuple(tuple(int((i ^ j).bit_count() == 1) for j in range(size))
               for i in range(size))
    gz = tuple(tuple(cells - 2 * i.bit_count() if i == j else 0 for j in range(size))
               for i in range(size))
    return gx, gz


def spin_swap(cells, first, second):
    first, second = cells - 1 - first, cells - 1 - second
    mask = (1 << first) | (1 << second)
    image = [j ^ (mask * (((j >> first) ^ (j >> second)) & 1))
             for j in range(1 << cells)]
    return tuple(tuple(int(i == target) for target in image) for i in range(1 << cells))


def spin_casimir(cells, sites):
    size = len(sites)
    return rational_sum((Q(size * (4 - size), 4), rational_identity(1 << cells)),
                        *((1, spin_swap(cells, i, j)) for i, j in combinations(sites, 2)))


def spin_projectors(cells, sites, spins):
    identity = rational_identity(1 << cells)
    casimir = spin_casimir(cells, sites)
    spectrum = {j: j * (j + 1) for j in spins}
    projectors = {}
    for j, value in spectrum.items():
        factors = (rational_sum((1 / Q(value - other), casimir),
                                (-other / Q(value - other), identity))
                   for k, other in spectrum.items() if k != j)
        projectors[j] = reduce(rational_product, factors, identity)
    return projectors


def assert_commutes(left, right):
    assert rational_product(left, right) == rational_product(right, left)


def certify_square_source(root, spectrum, eta, generators):
    """Prove positivity and compute the row state from the dephased seed."""
    size = len(root)
    identity = rational_identity(size)
    coefficients, projectors = zip(*spectrum)
    verify_projectors(projectors, identity)
    assert root == rational_sum(*spectrum)
    assert 0 < eta < min(coefficients)
    assert all(root[i][i] == 1 for i in range(size))
    seed = rational_sum((1 / (size * (1 - eta)), root),
                        (-eta / (size * (1 - eta)), identity))
    assert rational_trace(seed) == 1
    dephased = tuple(tuple(entry if i == j else (1 - eta) * entry
                           for j, entry in enumerate(row))
                     for i, row in enumerate(seed))
    assert dephased == rational_sum((Q(1, size), root))
    square = rational_product(dephased, dephased)
    purity = rational_trace(square)
    beat = rational_sum((1 / purity, square))
    assert rational_trace(beat) == 1
    for matrix, generator in product((seed, dephased, beat), generators):
        assert_commutes(matrix, generator)

    ranks = [rational_trace(p) for p in projectors]
    assert all(rank > 0 for rank in ranks)
    return beat, {
        "physical_dimension": size,
        "eta": str(eta),
        "root_eigenvalues": list(map(str, coefficients)),
        "root_eigenvalue_multiplicities": list(map(int, ranks)),
        "root_min_eigenvalue": str(min(coefficients)),
        "seed_min_eigenvalue": str((min(coefficients) - eta) / (size * (1 - eta))),
        "seed_rank": size,
        "collective_generator_commutators": "zero",
        "trace_root_square": str(purity * size ** 2),
        "purity_after_dephasing": str(purity),
        "preparation_success": str(purity / size),
    }


def certify_sharp_herald(beat, bell_sectors, thinning, mass, generators):
    """Apply the fixed pre-setting effect and compute the exact accepted state."""
    code = rational_sum(*((1, p) for p in bell_sectors))
    identity = rational_identity(len(code))
    verify_projectors((*bell_sectors, rational_sum((1, identity), (-1, code))), identity)
    keep = rational_sum((1, code), (thinning - 1, bell_sectors[0]))
    assert 0 < thinning < 1
    assert_commutes(beat, keep)
    after_thinning = rational_product(keep, beat)
    raw_mass = rational_trace(after_thinning)
    coin = mass / raw_mass
    assert 0 < coin < 1
    effect = rational_sum((coin, keep))
    for generator in generators:
        assert_commutes(effect, generator)
    # The effect has eigenvalues coin*thinning, coin and 0 on the three
    # orthogonal pieces. The reducing square-root update is effect * beat.
    accepted = rational_product(effect, beat)
    assert rational_trace(accepted) == mass
    assert_commutes(beat, code)
    return accepted, {
        "herald_code_mass": str(rational_trace(rational_product(code, beat))),
        "singlet_thinning": str(thinning),
        "mass_after_thinning": str(raw_mass),
        "final_coin": str(coin),
        "p_H": str(mass),
        "p_reject": str(1 - mass),
    }


def certify_sharp_atoms(accepted, bell_sectors, mass, source_rows, born_rows):
    """Evaluate products in the exact logical Pauli representation of the code."""
    # Order agrees with both physical encodings below.
    bell_vectors = ((0, 1, -1, 0), (1, 0, 0, 1), (0, 1, 1, 0), (1, 0, 0, -1))
    logical_bells = tuple(tuple(tuple(Q(a * b, 2) for b in vector) for a in vector)
                          for vector in bell_vectors)
    populations = tuple(rational_trace(rational_product(p, accepted)) for p in bell_sectors)
    ranks = tuple(int(rational_trace(p)) for p in bell_sectors)
    assert len(set(ranks)) == 1 and ranks[0] > 0
    assert all(population > 0 for population in populations)
    density = tuple(population / rank for population, rank in zip(populations, ranks))
    assert accepted == rational_sum(*zip(density, bell_sectors))
    logical = rational_sum(*zip(populations, logical_bells))
    assert rational_trace(logical) == mass

    x, z = ((0, 1), (1, 0)), ((1, 0), (0, -1))
    eye = rational_identity(2)
    identity = rational_identity(4)
    alice = tuple(rational_sum((-1, tensor(axis, eye))) for axis in (x, z))
    bob = tuple(rational_sum((Q(3, 5), tensor(eye, x)), (Q(sign * 4, 5), tensor(eye, z)))
                for sign in (1, -1))
    for setting in (*alice, *bob):
        assert setting == tuple(zip(*setting))
        assert rational_product(setting, setting) == identity
    for a, b in product(alice, bob):
        assert_commutes(a, b)

    joint = []
    for x_setting, y_setting in SETTINGS:
        effects = []
        row = []
        for a, b in OUTCOMES:
            ea = rational_sum((Q(1, 2), identity), (Q(a, 2), alice[x_setting]))
            eb = rational_sum((Q(1, 2), identity), (Q(b, 2), bob[y_setting]))
            effect = rational_product(ea, eb)
            effects.append(effect)
            row.append(rational_trace(rational_product(logical, effect)))
        verify_projectors(effects, identity)
        assert sum(row) == mass and min(row) > 0
        joint.append(tuple(row))
    conditional = tuple(tuple(entry / mass for entry in row) for row in joint)
    assert tuple(joint) == source_rows and conditional == born_rows
    correlators = tuple(sum(a * b * entry for (a, b), entry in zip(OUTCOMES, row))
                        for row in conditional)
    score = sum(sign * corr for sign, corr in zip(CHSH_SIGNS, correlators))
    assert score == Q(21, 10) and mass * score == Q(42, 125)
    return {
        "accepted_bell_gauge_ranks": list(ranks),
        "accepted_conditional_bell_populations": [str(p / mass) for p in populations],
        "cross_setting_commutators": "zero",
        "correlators": list(map(str, correlators)),
        "conditional_born_rows": [list(map(str, row)) for row in conditional],
        "joint_born_rows": [list(map(str, row)) for row in joint],
        "conditional_chsh": str(score),
        "weighted_chsh": str(mass * score),
    }


def certify_five_spin_square(mass, source_rows, born_rows):
    """R468 sharp readouts on the shared spin-3/2 multiplicity."""
    half = Q(1, 2)
    pair = spin_projectors(5, (0, 1), (0, 1))
    triple = spin_projectors(5, (2, 3, 4), (half, 3 * half))
    total = spin_projectors(5, tuple(range(5)), (half, 3 * half, 5 * half))
    labels = ((1, 3, 5), (1, 3, 3), (0, 3, 3), (1, 1, 3),
              (1, 3, 1), (1, 1, 1), (0, 1, 1))
    sectors = tuple(rational_product(rational_product(pair[a], triple[b * half]), total[j * half])
                    for a, b, j in labels)
    assert tuple(map(rational_trace, sectors)) == (6, 4, 4, 8, 2, 4, 4)
    coefficients = (1, Q(11, 5), Q(7, 25), Q(19, 25), Q(1, 25), Q(19, 25), Q(43, 25))
    spectrum = tuple(zip(coefficients, sectors))
    generators = collective_generators(5)
    beat, receipt = certify_square_source(rational_sum(*spectrum), spectrum, Q(1, 50), generators)

    # Four real highest weights in the order Psi-, Phi+, Psi+, Phi-.
    highest = ((3, 3, -2, -2, -2), (1, -1, 0, 0, 0), (0, 0, 1, -1, 0), (0, 0, 1, 1, -2))
    masks = (16, 8, 4, 2, 1)
    ladders = tuple(tuple(tuple(
        sum(c for bit, c in zip(masks, column) if state & bit) if state.bit_count() == w else 0
        for state in range(32)) for w in range(1, 5)) for column in highest)
    norms = tuple(tuple(sum(entry * entry for entry in vector) for vector in ladder)
                  for ladder in ladders)
    assert norms == tuple(tuple(scale * comb(3, k) for k in range(4)) for scale in (30, 2, 2, 6))
    assert all(sum(a * b for a, b in zip(v, w)) == 0
               for left, right in combinations(ladders, 2) for v, w in zip(left, right))

    # In each weight, normalizing the four orthogonal columns gives an
    # isometric Bell basis. The positive square-root scale of a matrix unit
    # is independent of the weight, so rational units suffice for symmetry.
    units = {}
    for i, j in product(range(4), repeat=2):
        units[i, j] = tuple(tuple(
            sum(Q(ladders[i][k][row] * ladders[j][k][col], norms[j][k]) for k in range(4))
            for col in range(32)) for row in range(32))
        for generator in generators:
            assert_commutes(units[i, j], generator)
    bells = tuple(units[i, i] for i in range(4))
    assert (bells[0], bells[1], rational_sum((1, bells[2]), (1, bells[3]))) == sectors[1:4]
    assert rational_sum(*((1, p) for p in bells)) == total[3 * half]
    accepted, herald = certify_sharp_herald(beat, bells, Q(2509, 3025), mass, generators)
    return {**receipt, **herald, **certify_sharp_atoms(accepted, bells, mass, source_rows, born_rows),
            "readout_register": "shared five-cell spin-3/2 code",
            "source_trial_herald": str(Q(receipt["preparation_success"]) * mass)}


def certify_six_spin_square(mass, source_rows, born_rows):
    """R468 sharp triplet readouts with a joint spin-one gauge herald."""
    eye = rational_identity(8)
    identity = rational_identity(64)
    swaps = tuple(spin_swap(3, i, j) for i, j in combinations(range(3), 2))
    f12, f13, f23 = swaps
    local_p = rational_sum(*((Q(1, 3), swap) for swap in swaps))
    local_q = rational_sum((1, eye), (-1, local_p))
    verify_projectors((local_p, local_q), eye)
    # The two local logical axes are x_raw/sqrt(3) and z.
    x_raw = rational_sum((1, f23), (-1, f13))
    z = rational_sum((1, local_p), (-1, f12))
    for axis in (x_raw, z):
        assert axis == tuple(zip(*axis))
        assert rational_product(axis, local_q) == axis
        for generator in collective_generators(3):
            assert_commutes(axis, generator)
    assert rational_product(x_raw, x_raw) == rational_sum((3, local_q))
    assert rational_product(z, z) == local_q
    xz, zx = rational_product(x_raw, z), rational_product(z, x_raw)
    assert xz == rational_sum((-1, zx))

    pp, qp, pq, qq = (tensor(a, b) for a, b in
                      ((local_p, local_p), (local_q, local_p), (local_p, local_q), (local_q, local_q)))
    triplet = rational_sum((Q(1, 2), rational_product(qq, spin_casimir(6, tuple(range(6))))))
    singlet = rational_sum((1, qq), (-1, triplet))
    for axis in (tensor(x_raw, eye), tensor(z, eye), tensor(eye, x_raw), tensor(eye, z)):
        assert_commutes(axis, triplet)
    xx = rational_sum((Q(1, 3), tensor(x_raw, x_raw)))
    zz = tensor(z, z)
    bells = tuple(rational_sum((Q(1, 4), qq), (Q(x_sign, 4), xx), (Q(z_sign, 4), zz),
                               (Q(x_sign * z_sign, 4), rational_product(xx, zz)))
                  for x_sign, z_sign in ((-1, -1), (1, 1), (1, -1), (-1, 1)))
    triplet_bells = tuple(rational_product(triplet, p) for p in bells)
    singlet_bells = tuple(rational_product(singlet, p) for p in bells)
    assert tuple(map(rational_trace, (*triplet_bells, *singlet_bells))) == (3, 3, 3, 3, 1, 1, 1, 1)

    cycle = rational_product(f12, f23)
    inverse = rational_product(f23, f12)
    cycle_difference = rational_sum((1, cycle), (-1, inverse))
    yy = rational_sum((Q(-1, 3), tensor(cycle_difference, cycle_difference)))
    assert yy == rational_sum((-1, rational_product(xx, zz)))
    exchange = reduce(rational_product, (spin_swap(6, i, i + 3) for i in range(3)), identity)
    equal_cycles = rational_sum((Q(1, 2), tensor(cycle, cycle)),
                                (Q(1, 2), tensor(inverse, inverse)))
    split_cycles = rational_sum(*((Q(1, 4), term) for term in
                                  (tensor(cycle, eye), tensor(inverse, eye),
                                   tensor(eye, cycle), tensor(eye, inverse))))
    delta = rational_product(rational_sum((1, split_cycles), (-1, equal_cycles)), exchange)
    root = rational_sum((1, identity), (Q(-2, 5), yy), (Q(8, 15), delta))
    mixed = rational_sum((1, qp), (1, pq))
    mixed_plus = rational_sum((Q(1, 2), mixed), (Q(1, 2), rational_product(mixed, exchange)))
    mixed_minus = rational_sum((1, mixed), (-1, mixed_plus))
    projectors = (pp, mixed_plus, mixed_minus, *triplet_bells, *singlet_bells)
    coefficients = (1, Q(7, 5), Q(3, 5),
                    Q(11, 5), Q(3, 5), Q(3, 5), Q(3, 5),
                    Q(3, 5), Q(11, 5), Q(3, 5), Q(3, 5))
    generators = collective_generators(6)
    beat, receipt = certify_square_source(root, tuple(zip(coefficients, projectors)), Q(1, 4), generators)
    accepted, herald = certify_sharp_herald(beat, triplet_bells, Q(117, 121), mass, generators)
    return {**receipt, **herald,
            **certify_sharp_atoms(accepted, triplet_bells, mass, source_rows, born_rows),
            "readout_register": "disjoint triplets 1–3 and 4–6",
            "herald_gauge": "joint total spin 1 inside the two local spin-1/2 codes",
            "source_trial_herald": str(Q(receipt["preparation_success"]) * mass)}


def certify(pauli, pinching, herald, canonical_bell):
    gaussian = pauli["Gaussian"]
    zero, one, imaginary = (pauli[key] for key in ("ZERO", "ONE", "I"))
    multiply, adjoint = (pauli[key] for key in ("multiply", "adjoint"))
    identity2, x, y, z = (pauli[key] for key in ("IDENTITY", "X", "Y", "Z"))
    identity = tensor(tensor(identity2, identity2), identity2)
    zero_matrix = combine((0, identity))

    def local(matrix, slot):
        factors = [identity2] * 3
        factors[slot] = matrix
        return tensor(tensor(factors[0], factors[1]), factors[2])

    def lift(real_matrix):
        return tuple(tuple(gaussian(Q(entry)) for entry in row) for row in real_matrix)

    def comm(left, right):
        return combine((1, multiply(left, right)), (-1, multiply(right, left)))

    def trace(matrix):
        # The source replay's trace function is specialized to a single cell.
        value = sum((matrix[i][i] for i in SLOTS), zero)
        assert value.im == 0
        return value.re

    def projector(matrix, rank):
        assert adjoint(matrix) == matrix and multiply(matrix, matrix) == matrix
        assert trace(matrix) == rank

    x_slots, y_slots, z_slots = (
        tuple(local(axis, slot) for slot in range(3)) for axis in (x, y, z)
    )
    gx, gy, gz = (combine(*((1, m) for m in axes)) for axes in (x_slots, y_slots, z_slots))
    assert comm(gx, gz) == tuple(tuple((imaginary * entry).scale(-2) for entry in row)
                                  for row in gy)
    assert all(not entry.im for g in (gx, gz) for row in g for entry in row)
    minors = {}
    for names, generators in (("Z,X", (gz, gx)), ("X,Z", (gx, gz))):
        constraints = constraint_rows(generators)
        rows, cols, det = elimination(constraints)
        assert len(rows) == 59 and det.denominator == 1
        minors[names] = dict(rows=rows, columns=cols, determinant=str(det),
                             determinant_mod_101=int(det) % 101)
    assert minors["Z,X"]["determinant_mod_101"] == 41
    assert minors["X,Z"]["determinant"] == "115964116992"

    def swap(first, second):
        bits = list(product(range(2), repeat=3))
        order = [0, 1, 2]
        order[first], order[second] = order[second], order[first]
        return tuple(tuple(one if target == tuple(source[i] for i in order) else zero
                           for source in bits) for target in bits)

    ab, bs, other = (swap(*pair) for pair in ((0, 1), (1, 2), (0, 2)))
    order = comm(ab, bs)
    basis = (identity, ab, bs, other, order)
    assert all(comm(g, matrix) == zero_matrix for g, matrix in product((gx, gz), basis))
    symmetric = combine(*((Q(1, 3), s) for s in (ab, bs, other)))
    mixed = combine((1, identity), (-1, symmetric))
    projector(symmetric, 4)
    projector(mixed, 4)
    assert multiply(order, order) == combine((-3, mixed))

    # Restrict the commutant to its scalar symmetric action and the weight-one
    # zero-sum space with basis (e1-e4, e2-e4).
    restrictions = []
    for matrix in basis:
        assert multiply(matrix, symmetric) == combine((matrix[0][0].re, symmetric))
        coordinates = [matrix[0][0].re]
        for j in (1, 2):
            image = [row[j] + (-row[4]) for row in matrix]
            assert all(entry.im == 0 for entry in image)
            assert all(image[i] == zero for i in (0, 3, 5, 6, 7))
            assert image[1] + image[2] + image[4] == zero
            coordinates.extend((image[1].re, image[2].re))
        restrictions.append(coordinates)
    _, restricted_columns, restricted_det = elimination(tuple(zip(*restrictions)))
    assert len(restricted_columns) == 5 and restricted_det == -18

    def chsh(correlators):
        return sum(sign * value for sign, value in zip(CHSH_SIGNS, correlators))

    def bell(terms):
        return combine(*zip(CHSH_SIGNS, terms))

    # A nonconstant saturation witness, with all four signed settings equal to F_AB.
    assert multiply(ab, ab) == identity
    assert bell((multiply(ab, ab),) * 4) == combine((2, identity))

    spin_pair = combine(*((1, multiply(axes[0], axes[1])) for axes in
                          (x_slots, y_slots, z_slots)))
    assert spin_pair == combine((2, ab), (-1, identity))
    singlet = combine((Q(1, 2), identity), (Q(-1, 2), ab))
    triplet = combine((1, identity), (-1, singlet))
    projector(singlet, 2)
    projector(triplet, 6)
    rho = combine((Q(1, 8), identity), (Q(-3, 32), spin_pair))
    assert rho == combine((Q(13, 32), singlet), (Q(1, 32), triplet))
    assert trace(rho) == 1 and all(comm(g, rho) == zero_matrix for g in (gx, gz))
    accepted, xor, canonical_rows, canonical_score = accepted_source(pauli, herald, canonical_bell)
    p_herald = trace(accepted)
    assert p_herald == Q(4, 25) and accepted == combine((p_herald, rho))
    assert trace(multiply(accepted, combine((2, identity)))) == Q(8, 25)
    seed = (0, 0, 1, 0, -1, 0, 0, 0)
    eta = Q(1, 4)
    pinched = lift(pinching["pinch"](pinching["pure"](seed), eta))
    assert trace(pinched) == 1

    alice_axes = ((-1, 0, 0), (0, -1, 0))
    bob_axes = tuple((Q(3, 5), Q(sign * 4, 5), 0) for sign in (1, -1))
    alice = tuple(combine(*zip(axis, (x_slots[0], y_slots[0], z_slots[0])))
                  for axis in alice_axes)
    bob = tuple(combine(*zip(axis, (x_slots[1], y_slots[1], z_slots[1])))
                for axis in bob_axes)
    framed = alice + bob
    assert all(adjoint(obs) == obs and multiply(obs, obs) == identity for obs in framed)
    assert all(comm(a, b) == zero_matrix for a, b in product(alice, bob))
    obstructions = {}
    for name, obs in zip(("A0", "A1", "B0", "B1"), framed):
        for axis, g in (("X", gx), ("Z", gz)):
            defect = comm(g, obs)
            if defect != zero_matrix:
                i, j = next((i, j) for i, j in product(SLOTS, repeat=2) if defect[i][j] != zero)
                value = defect[i][j]
                obstructions[name] = dict(generator=axis, row=i, column=j,
                                          real=str(value.re), imag=str(value.im))
                break
    assert len(obstructions) == 4
    marked_effect = combine((Q(1, 2), identity), (Q(1, 2), z_slots[0]))
    assert comm(gx, marked_effect)[0][4] == -one

    paired = tuple(multiply(a, b) for a, b in product(alice, bob))
    bell_op = bell(paired)
    defect_product = multiply(comm(*alice), comm(*bob))
    assert defect_product == combine((Q(96, 25), multiply(*z_slots[:2])))
    assert combine((1, multiply(bell_op, bell_op)), (1, defect_product)) == combine((4, identity))

    correlators = (Q(9, 20), Q(9, 20), Q(3, 5), Q(-3, 5))
    assert chsh(correlators) == canonical_score == Q(21, 10)
    born_rows = tuple(tuple((1 + a * b * e) / 4 for a, b in OUTCOMES) for e in correlators)

    def check_product_readouts(left, right, state, mass):
        assert all(adjoint(obs) == obs and multiply(obs, obs) == identity for obs in left + right)
        assert all(comm(a, b) == zero_matrix for a, b in product(left, right))
        assert all(trace(multiply(state, obs)) == 0 for obs in left + right)
        assert tuple(trace(multiply(state, multiply(a, b))) for a, b in product(left, right)) == tuple(
            mass * e for e in correlators)
        rows = []
        for (x_setting, y_setting), expected in zip(SETTINGS, born_rows):
            first, second = left[x_setting], right[y_setting]
            joint = tuple(multiply(
                combine((Q(1, 2), identity), (Q(a, 2), first)),
                combine((Q(1, 2), identity), (Q(b, 2), second)),
            ) for a, b in OUTCOMES)
            for effect in joint:
                projector(effect, 2)
            assert combine(*((1, effect) for effect in joint)) == identity
            row = tuple(trace(multiply(state, effect)) for effect in joint)
            assert row == tuple(mass * probability for probability in expected)
            rows.append(row)
        return tuple(rows)

    assert check_product_readouts(alice, bob, rho, 1) == canonical_rows == born_rows
    check_product_readouts(alice, bob, pinched, 1)
    source_rows = check_product_readouts(alice, bob, accepted, p_herald)
    weighted_score = trace(multiply(accepted, bell_op))
    assert weighted_score == Q(42, 125)

    # Multiplying the Q8 generators by phases does not change their commutant.
    q8_generators = (tensor(tensor(x, x), x), tensor(tensor(z, z), z))
    q8_rank = len(elimination(constraint_rows(q8_generators))[0])
    assert q8_rank == 48
    x1, z1 = multiply(x_slots[0], x_slots[2]), multiply(z_slots[1], z_slots[2])
    x2, z2 = multiply(x_slots[1], x_slots[2]), multiply(z_slots[0], z_slots[2])
    y1, y2 = (tuple(tuple(imaginary * entry for entry in row) for row in multiply(a, b))
              for a, b in ((x1, z1), (x2, z2)))
    encoded_a, encoded_b = (x1, y1, z1), (x2, y2, z2)
    for px, py, pz in (encoded_a, encoded_b):
        assert all(adjoint(p) == p and multiply(p, p) == identity for p in (px, py, pz))
        assert comm(px, pz) == combine((-2, multiply(pz, px)))
    assert all(comm(a, b) == zero_matrix for a, b in product(encoded_a, encoded_b))
    assert all(comm(g, p) == zero_matrix for g, p in product(q8_generators, encoded_a + encoded_b))
    assert tuple(multiply(a, b) for a, b in zip(encoded_a, encoded_b)) == tuple(
        multiply(axes[0], axes[1]) for axes in (x_slots, y_slots, z_slots))
    q8_alice = (combine((-1, x1)), combine((-1, y1)))
    q8_bob = tuple(combine((Q(3, 5), x2), (Q(sign * 4, 5), y2)) for sign in (1, -1))
    assert comm(gz, q8_alice[0]) != zero_matrix
    assert check_product_readouts(q8_alice, q8_bob, accepted, p_herald) == source_rows

    # The 24 proper signed permutations reproduce the first two SO(3) moments.
    rotations = []
    for perm in permutations(range(3)):
        inversions = sum(perm[i] > perm[j] for i in range(3) for j in range(i + 1, 3))
        for signs in product((1, -1), repeat=3):
            if signs[0] * signs[1] * signs[2] == (-1) ** inversions:
                rotations.append(tuple(tuple(signs[j] * (perm[j] == i) for j in range(3))
                                       for i in range(3)))
    assert len(rotations) == 24
    assert all(sum(r[i][j] for r in rotations) == 0 for i, j in product(range(3), repeat=2))
    assert all(sum(r[i][j] * r[k][l] for r in rotations) == 8 * (i == k) * (j == l)
               for i, j, k, l in product(range(3), repeat=4))
    dots = tuple(sum(a * b for a, b in zip(left, right))
                 for left, right in product(alice_axes, bob_axes))
    for dot, expected in zip(dots, born_rows):
        averaged = combine((dot / 3, spin_pair))
        assert averaged != zero_matrix
        assert all(comm(g, averaged) == zero_matrix for g in (gx, gz))
        for (a, b), probability in zip(OUTCOMES, expected):
            joint = combine((Q(1, 4), identity), (a * b * dot / 12, spin_pair))
            eigenvalues = ((1 - a * b * dot) / 4, (1 + a * b * dot / 3) / 4)
            assert min(eigenvalues) >= 0
            assert joint == combine(*zip(eigenvalues, (singlet, triplet)))
            assert joint != combine((Q(1, 4), identity))
            assert trace(multiply(rho, joint)) == probability

    return {
        "constraint_shape": [128, 64],
        "rank": 59,
        "complex_nullity": 5,
        "minors": minors,
        "sector_ranks": [4, 4],
        "restriction_determinant": str(restricted_det),
        "sharp_bound": "2",
        "invariant_saturation_settings": ["F_AB"] * 4,
        "werner_eigenvalues": {"singlet": "13/32", "triplet": "1/32"},
        "pinched_seed": seed,
        "pinching_strength": str(eta),
        "setting_order": SETTINGS,
        "outcome_order": OUTCOMES,
        "correlators": list(map(str, correlators)),
        "born_rows": [list(map(str, row)) for row in born_rows],
        "framed_chsh": str(chsh(correlators)),
        "framed_generator_witnesses": obstructions,
        "marked_effect_GX_entry_0_4": "-1",
        "framed_commutator_product": "(96/25) Z_A Z_B",
        "joint_twirl_rotation_count": len(rotations),
        "joint_twirl_chsh": str(chsh(correlators)),
        "joint_twirl_marginal": "I/2",
        "joint_twirl_factorizes": False,
        "one_flag_accepted_source": {
            "p_H": str(p_herald),
            "relative_pauli_weights": list(map(str, xor)),
            "joint_born_rows": [list(map(str, row)) for row in source_rows],
            "weighted_framed_chsh": str(weighted_score),
            "weighted_invariant_saturation_chsh": "8/25",
        },
        "q8": {
            "constraint_rank": q8_rank,
            "complex_nullity": 64 - q8_rank,
            "commutant": "M4(C)",
            "same_accepted_state_and_born_rows": True,
            "conditional_chsh": str(canonical_score),
        },
        "five_spin_shared": certify_five_spin(
            pauli, accepted, p_herald, source_rows, alice_axes, bob_axes),
        "normalized_square_sharp": {
            "five_spin_shared": certify_five_spin_square(p_herald, source_rows, born_rows),
            "six_spin_disjoint_readouts": certify_six_spin_square(p_herald, source_rows, born_rows),
        },
    }


def main():
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("experiments_repo", type=Path, help="trureturing-experiments checkout")
    args = parser.parse_args()
    directory = args.experiments_repo / PINCHING
    pauli = run_path(str(directory / "ch39-quaternion-bloch-noncentral.py"))
    pinching = run_path(str(directory / "ch39-fixed-pinching-lorentz-covariance.py"))
    experiments = args.experiments_repo / "experiments"
    herald = run_path(str(experiments / "quantum-geometry/replay/flat-product-fixed-herald-singlet.py"))
    canonical_bell = run_path(str(experiments / "ch39-omega-research/replay/ch39-native-folded-bell-bound.py"))
    print(json.dumps(certify(pauli, pinching, herald, canonical_bell), indent=2))


if __name__ == "__main__":
    main()
