"""Exact commutant and CHSH certificates on three and five spin-half cells."""

import argparse
from fractions import Fraction as Q
from functools import reduce
from itertools import permutations, product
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
