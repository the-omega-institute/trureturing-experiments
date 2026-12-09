"""Exact two-copy pinching loss, minimax binary readout, and copy controls."""

from fractions import Fraction as Q
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path


def tensor_square(matrix, pairs):
    def entry(i, j, k, l):
        a, b = matrix[i][k]
        c, d = matrix[j][l]
        return a*c-b*d, a*d+b*c

    return tuple(tuple(entry(i, j, k, l) for k, l in pairs) for i, j in pairs)


def expectation(operator, state):
    real = sum(coefficient*state[column][row][0] for (row, column), coefficient in operator.items())
    imag = sum(coefficient*state[column][row][1] for (row, column), coefficient in operator.items())
    assert imag == 0
    return real


def copy_operators(pairs):
    indices = {pair: index for index, pair in enumerate(pairs)}
    same = {}
    symmetric = {}
    antisymmetric = {}
    signed = {}
    for row, (i, j) in enumerate(pairs):
        if i == j:
            same[row, row] = Q(1)
        else:
            exchanged = indices[j, i]
            signed[row, exchanged] = Q(1)
            symmetric[row, row] = symmetric[row, exchanged] = Q(1, 2)
            antisymmetric[row, row], antisymmetric[row, exchanged] = Q(1, 2), Q(-1, 2)
    return same, symmetric, antisymmetric, signed


def twirled_flat_state(size, pairs):
    # Exact integer coordinates in the basis (1, omega), with omega**2=-1-omega.
    roots = ((1, 0), (0, 1), (-1, -1))
    moments = {}
    for exponent in range(-2, 3):
        samples = tuple(roots[(phase*exponent) % 3] for phase in range(3))
        real, imag = (sum(sample[k] for sample in samples) for k in range(2))
        assert imag == 0
        moments[exponent] = Q(real, 3)

    def entry(i, j, k, l):
        # Independent phase averaging factors over the coordinates.
        exponents = tuple(int(i == n)+int(j == n)-int(k == n)-int(l == n)
                          for n in range(size))
        return prod(moments[exponent] for exponent in exponents)/size**2, Q(0)

    return tuple(tuple(entry(i, j, k, l) for k, l in pairs) for i, j in pairs)


def main():
    baseline = run_path(str(Path(__file__).with_name("ch39-curvature-ensemble-roof.py")))
    projector, average, pinch, purity = (baseline[key] for key in (
        "projector", "average", "pinch", "purity"))
    size = 8
    eta = Q(1, 2)
    g = eta*(2-eta)
    pairs = tuple(product(range(size), repeat=2))
    same, symmetric, antisymmetric, signed = copy_operators(pairs)
    effect = {entry: Q(2, 3)*g*value for entry, value in symmetric.items()}
    signed = {entry: g*value for entry, value in signed.items()}

    flat = projector((1,)*size)
    coordinates = tuple((Q(1, size), projector(tuple(int(i == j) for i in range(size))))
                        for j in range(size))
    mixed = average(coordinates)
    mixed_twice = tensor_square(mixed, pairs)
    twirl = twirled_flat_state(size, pairs)
    for i, j in product(range(size**2), repeat=2):
        entry = i, j
        assert twirl[i][j] == (Q(same.get(entry, 0)+2*symmetric.get(entry, 0), size**2), 0)
        difference = Q(same.get(entry, 0)+2*antisymmetric.get(entry, 0), size**2)
        assert 2*mixed_twice[i][j][0]-twirl[i][j][0] == difference
    assert expectation(effect, twirl) == 2*expectation(effect, mixed_twice)

    error = g*Q(size-1, 3*size)
    complex_mixed = average(((Q(2, 5), coordinates[0][1]),
                             (Q(3, 5), projector((1, 1j, 2, 0, 0, 0, 0, 0)))))
    for state in (mixed, flat, complex_mixed):
        iid = tensor_square(state, pairs)
        diagonal = sum(state[i][i][0]**2 for i in range(size))
        coherence = sum(a*a+b*b for i, row in enumerate(state)
                        for j, (a, b) in enumerate(row) if i != j)
        target = purity(state)-purity(pinch(state, eta))
        assert target == g*coherence == expectation(signed, iid)
        assert expectation(effect, iid) == g*(1-diagonal+coherence)/3
        assert abs(expectation(effect, iid)-target) <= error
    assert expectation(effect, mixed_twice) == error == Q(7, 32)
    assert expectation(effect, tensor_square(flat, pairs)) == 2*error
    assert expectation(signed, tensor_square(flat, pairs)) == 3*error

    walsh = tuple((Q(1, size), projector(tuple((-1)**bin(i & row).count("1")
                                               for i in range(size))))
                  for row in range(size))
    assert average(walsh) == mixed
    iid_outputs = []
    shared_outputs = []
    for ensemble in (coordinates, walsh):
        iid = tensor_square(average(ensemble), pairs)
        assert iid == mixed_twice
        shared = average(tuple((weight, tensor_square(state, pairs))
                               for weight, state in ensemble))
        iid_outputs.append((expectation(effect, iid), expectation(signed, iid)))
        shared_outputs.append((expectation(effect, shared), expectation(signed, shared)))
    assert iid_outputs == [(Q(7, 32), 0)]*2
    assert shared_outputs == [(0, 0), (Q(7, 16), Q(21, 32))]
    print(f"eight-slot half-pinching minimax binary error {error}, exact signed target up to {3*error}")
    print(f"iid (binary probability, signed mean) {iid_outputs}")
    print(f"shared branch (binary probability, signed mean) {shared_outputs}")


if __name__ == "__main__":
    main()
