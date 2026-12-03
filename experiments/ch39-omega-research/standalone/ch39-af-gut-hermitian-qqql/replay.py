"""Signed CAR certificate for the chapter 39 Hermitian QQQL contact.

Python 3.10+, NumPy only for numerical spectral cross-checks. Integer and
rational assertions certify the invariant subspace and the trace moments.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import gcd, lcm, sqrt
import json

import numpy as np

FIELDS = list(product(range(4), range(2), range(2)))
NUM_MODES = len(FIELDS)
DIMENSION = 1 << NUM_MODES
FULL_MASK = DIMENSION - 1


def apply_car(state, modes, create):
    """Apply operators in the supplied action order (rightmost first)."""
    sign = 1
    for mode in modes:
        bit = 1 << mode
        if bool(state & bit) == create:
            return None
        sign *= (-1) ** ((state & (bit - 1)).bit_count())
        state ^= bit
    return state, sign


def creation_coefficients():
    # O = epsilon_color epsilon_weak epsilon_spin Q Q Q L.
    # O^dagger acts in the order in which the fields occur in O.
    coefficients = defaultdict(int)
    for colors in permutations(range(3)):
        color_sign = (-1) ** sum(a > b for a, b in combinations(colors, 2))
        for i, k, alpha, gamma in product(range(2), repeat=4):
            labels = [(colors[0], i, alpha), (colors[1], 1-i, 1-alpha),
                      (colors[2], k, gamma), (3, 1-k, 1-gamma)]
            modes = [FIELDS.index(label) for label in labels]
            state, sign = apply_car(0, modes, True)
            coefficients[state] += sign * color_sign * (-1) ** (i+k+alpha+gamma)
    return {state: value for state, value in coefficients.items() if value}


def dot(left, right):
    return sum(value * right.get(state, 0) for state, value in left.items())


def check_singlet(vector):
    # Check the simple off-diagonal generators in both directions and the
    # diagonal weights of SU(3), weak SU(2), spin SU(2), and hypercharge.
    for state in vector:
        occupied = [field for index, field in enumerate(FIELDS) if state >> index & 1]
        color_counts = [sum(c == a for c, _, _ in occupied) for a in range(3)]
        assert len(set(color_counts)) == 1
        assert sum(1 if w == 0 else -1 for _, w, _ in occupied) == 0
        assert sum(1 if s == 0 else -1 for _, _, s in occupied) == 0
        assert sum(1 if c < 3 else -3 for c, _, _ in occupied) == 0
    for axis, size in [(0, 3), (1, 2), (2, 2)]:
        for a in range(size-1):
            for source, target in [(a, a+1), (a+1, a)]:
                result = defaultdict(int)
                for old, value in vector.items():
                    for mode, field in enumerate(FIELDS):
                        if field[axis] != source:
                            continue
                        new_field = list(field)
                        new_field[axis] = target
                        new_mode = FIELDS.index(tuple(new_field))
                        removed = apply_car(old, [mode], False)
                        if removed is not None:
                            intermediate, first_sign = removed
                            added = apply_car(intermediate, [new_mode], True)
                            if added is not None:
                                new, second_sign = added
                                result[new] += value * first_sign * second_sign
                assert not any(result.values())


def signed_contact_graph(coefficients):
    """Build every nonzero entry of O^dagger and its adjoint exactly."""
    up = [dict() for _ in range(DIMENSION)]
    down = [dict() for _ in range(DIMENSION)]
    for mask, coefficient in coefficients.items():
        modes = [index for index in range(NUM_MODES) if mask >> index & 1]
        # Four creation operators in canonical increasing order have the
        # same sign in reversed order because (-1)^6 = +1.
        complement = FULL_MASK ^ mask
        state = complement
        while True:
            new, sign = apply_car(state, modes, True)
            assert new == state | mask
            assert apply_car(new, reversed(modes), False) == (state, sign)
            assert new not in up[state] and state not in down[new]
            up[state][new] = coefficient * sign
            down[new][state] = coefficient * sign
            if state == 0:
                break
            state = (state - 1) & complement
    return up, down


def action(vector, graph):
    result = defaultdict(int)
    for state, coefficient in vector.items():
        for target, amplitude in graph[state].items():
            result[target] += coefficient * amplitude
    return {state: value for state, value in result.items() if value}


def orthogonal_primitive(vector, basis):
    """Exact Gram-Schmidt, returning an integer vector or the zero vector."""
    residual = {state: Fraction(value) for state, value in vector.items()}
    for existing in basis:
        projection = Fraction(dot(residual, existing), dot(existing, existing))
        for state, value in existing.items():
            residual[state] = residual.get(state, 0) - projection * value
    denominator = lcm(*(value.denominator for value in residual.values()))
    integer = {state: int(value * denominator) for state, value in residual.items() if value}
    if not integer:
        return {}
    divisor = gcd(*integer.values())
    return {state: value // divisor for state, value in integer.items()}


def vacuum_sector(up, down):
    # The smallest subspace generated by O, O^dagger from vacuum. Each
    # vector has fixed particle number, so H0=N/4 preserves this subspace.
    basis = [{0: 1}]
    for vector in basis:
        for graph in (up, down):
            candidate = orthogonal_primitive(action(vector, graph), basis)
            if candidate:
                basis.append(candidate)
    norms = [dot(vector, vector) for vector in basis]
    assert all(dot(left, right) == 0 for left, right in combinations(basis, 2))
    assert len(basis) == 5 and norms == [1, 72, 2160, 72, 1]
    levels = []
    raw = []
    for vector in basis:
        check_singlet(vector)
        level, = {state.bit_count() // 4 for state in vector}
        levels.append(level)
        assert all(state.bit_count() == level * 4 for state in vector)
        image = action(vector, up)
        for state, value in action(vector, down).items():
            image[state] = image.get(state, 0) + value
        raw.append([dot(other, image) for other in basis])
        # Verify closure under O and O^dagger separately, exactly.
        for graph in (up, down):
            assert not orthogonal_primitive(action(vector, graph), basis)
    assert all(raw[i][j] == raw[j][i] for i in range(len(basis)) for j in range(len(basis)))
    matrix = np.array([[raw[i][j] / sqrt(norms[i]*norms[j])
                        for j in range(len(basis))] for i in range(len(basis))])
    return levels, norms, raw, matrix


def shell_counts():
    sites = [site for site in product(range(30), repeat=3) if sum(x*x for x in site) == 867]
    orbits = Counter(tuple(sorted(site)) for site in sites)
    edges = Counter(sum((a-b)**2 for a, b in zip(u, v)) for u, v in combinations(sites, 2))
    short_edges = {length: count for length, count in sorted(edges.items()) if length <= 804}
    assert (len(sites), sum(short_edges.values())) == (19, 135)
    assert sorted(orbits.values()) == [1, 3, 3, 6, 6]
    return {"sites": len(sites), "edges": sum(short_edges.values()),
            "site_orbits": [[list(site), count] for site, count in sorted(orbits.items())],
            "edge_length_squared_multiplicities": short_edges}


def matmul(left, right):
    return [[sum(a*b for a, b in zip(row, column)) for column in zip(*right)]
            for row in left]


def triality_witness(levels, norms, raw):
    # The same exact invariant singlet sector, with H0=-B instead of N/4.
    # B=|v_0><v_3|+|v_3><v_0| in the unnormalized orthogonal basis.
    size = len(levels)
    contact = [[Fraction(raw[i][j], norms[i]) for j in range(size)] for i in range(size)]
    bridge = [[0]*size for _ in range(size)]
    bridge[0][3] = norms[3]
    bridge[3][0] = norms[0]
    assert all((levels[i]-levels[j]) % 3 == 0 for i in range(size)
               for j in range(size) if bridge[i][j])
    assert all(entry >= 0 for row in contact for entry in row)
    plus = [[bridge[i][j]+contact[i][j] for j in range(size)] for i in range(size)]
    minus = [[bridge[i][j]-contact[i][j] for j in range(size)] for i in range(size)]
    plus_power = [[int(i == j) for j in range(size)] for i in range(size)]
    minus_power = [row[:] for row in plus_power]
    differences = []
    for degree in range(9):
        difference = sum(plus_power[i][i]-minus_power[i][i] for i in range(size))
        assert Fraction(difference).denominator == 1
        differences.append(int(difference))
        plus_power = matmul(plus_power, plus)
        minus_power = matmul(minus_power, minus)
    assert differences[:5] == [0, 0, 0, 0, 1105920]
    assert all(value >= 0 for value in differences)
    return {"trace_power_differences_degrees_0_to_8_at_abs_c_1": differences}


def main():
    coefficients = creation_coefficients()
    selected = sum(1 << FIELDS.index(field) for field in
                   [(0,0,0), (1,1,1), (2,0,0), (3,1,1)])
    assert coefficients[selected] == 4
    norm_squared = dot(coefficients, coefficients)
    assert norm_squared == 288
    check_singlet(coefficients)
    up, down = signed_contact_graph(coefficients)
    trace_v2 = 2 * sum(value*value for row in up for value in row.values())
    assert trace_v2 == 2 * (1 << (NUM_MODES-4)) * 288
    levels, norms, raw, matrix = vacuum_sector(up, down)
    assert levels == [0, 1, 2, 3, 4]
    assert raw == [[0, 144, 0, 0, 0], [144, 0, 8640, 0, 0],
                   [0, 8640, 0, 8640, 0], [0, 0, 8640, 0, 144],
                   [0, 0, 0, 144, 0]]
    energies = np.diag(levels)
    assert np.any(energies @ matrix != matrix @ energies)
    checks = []
    for beta in (0.125, 0.5, 1.0):
        zero = float(np.exp(-beta*np.array(levels)).sum())
        traces = []
        for coupling in (0.0, 0.05, 0.1, 0.2):
            positive = float(np.exp(-beta*np.linalg.eigvalsh(energies+coupling*matrix)).sum())
            negative = float(np.exp(-beta*np.linalg.eigvalsh(energies-coupling*matrix)).sum())
            assert np.isclose(positive, negative, rtol=1e-12)
            if coupling:
                assert positive > zero and positive > traces[-1]
            traces.append(positive)
        checks.append({"beta": beta, "couplings": [0, .05, .1, .2], "traces": traces})
    result = {"shell": shell_counts(), "fock_dimension": DIMENSION,
              "contact_monomials": len(coefficients), "selected_coefficient": coefficients[selected],
              "vacuum_contact_norm_squared": norm_squared, "full_fock_trace_V_squared": trace_v2,
              "singlet_sector": {"dimension": len(levels), "energies": levels, "basis_norms_squared": norms,
                                 "unnormalized_matrix_elements": raw, "numeric_gibbs_checks": checks},
              "triality_only": triality_witness(levels, norms, raw)}
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
