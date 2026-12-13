"""Check exact Pell-seed ceilings under coherent folded-cell gates."""

from collections import deque
from fractions import Fraction
from itertools import product
import json
from math import isqrt
from pathlib import Path
from runpy import run_path


INDICES = range(4)
BASIS = tuple(tuple(int(i == j) for i in INDICES) for j in INDICES)
IDENTITY = tuple(tuple(2 * i for i in column) for column in BASIS)


def make_gate(u, v, multiply, conjugate):
    columns = [
        multiply(conjugate(multiply(multiply(u, basis), conjugate(v))), BASIS[1])
        for basis in BASIS
    ]
    coefficients = [[2 * columns[j][i] for j in INDICES] for i in INDICES]
    assert all(value.denominator == 1 for row in coefficients for value in row)
    return tuple(tuple(int(value) for value in row) for row in coefficients)


def compose(left, right):
    products = [
        [sum(left[i][k] * right[k][j] for k in INDICES) for j in INDICES] for i in INDICES
    ]
    assert all(value % 2 == 0 for row in products for value in row)
    return tuple(tuple(value // 2 for value in row) for row in products)


def closure(generators):
    seen = {IDENTITY}
    frontier = deque(seen)
    while frontier:
        previous = frontier.popleft()
        for generator in generators:
            composed = compose(generator, previous)
            if composed not in seen:
                seen.add(composed)
                frontier.append(composed)
    return seen


def pullback(gate, signs):
    return tuple(
        tuple(Fraction(sum(gate[k][i] * signs[k] * gate[k][j] for k in INDICES), 4)
              for j in INDICES)
        for i in INDICES
    )


def apply_gate(gate, vector):
    doubled = [sum(x * y for x, y in zip(row, vector, strict=True)) for row in gate]
    assert all(value % 2 == 0 for value in doubled)
    return tuple(value // 2 for value in doubled)


def readout(vector, matrix):
    return sum(vector[i] * matrix[i][j] * vector[j] for i, j in product(INDICES, repeat=2))


def folded_controls():
    """Construct the addressed gates and the four terminal slot recipes."""
    here = Path(__file__).resolve().parent
    quantum = here.parents[1] / "quantum-geometry" / "replay" / "folded-singlet-herald-transport.py"
    geometry = run_path(str(quantum))
    multiply, conjugate = geometry["quaternion_product"], geometry["conjugate"]
    addresses = [(Fraction(1, 2), *(Fraction(sign, 2) for sign in signs))
                 for signs in product((-1, 1), repeat=3)]
    gates = {(u, v): make_gate(u, v, multiply, conjugate) for u, v in product(addresses, repeat=2)}
    assert len(set(gates.values())) == 64
    s0 = addresses[0]
    s1 = addresses[1]
    recipes = (
        (s0, s0, (-1, 1, -1, 1)),
        (s0, s1, (1, 1, -1, -1)),
        (s0, s1, (1, -1, 1, -1)),
        (s1, s0, (1, -1, -1, 1)),
    )
    return gates, recipes


def main():
    here = Path(__file__).resolve().parent
    cutoff = run_path(str(here / "ch39-rational-chsh-cutoff.py"))
    gates, recipes = folded_controls()
    assert sum(all(abs(value) == 1 for row in gate for value in row)
               for gate in gates.values()) == 32
    group = closure(set(gates.values()))
    assert len(group) == 576
    readouts = tuple(pullback(gates[u, v], signs) for u, v, signs in recipes)
    z, x, kron = cutoff["Z"], cutoff["X"], cutoff["kron"]
    assert readouts == (kron(z, z), kron(z, x), kron(x, z), kron(x, x))
    score_matrix = cutoff["chsh"](z, x, z, x)
    records = []
    for m, n in cutoff["pell_parameters"](200_000):
        seed = (m, n, n, -m)
        height = m*m + n*n
        expected = Fraction(2*(m*m - n*n + 2*m*n), height)
        scores = []
        for gate in group:
            vector = apply_gate(gate, seed)
            assert sum(x*x for x in vector) == 2*height and sum(vector) % 2 == 0
            numerator = readout(vector, score_matrix)
            assert numerator % 2 == 0
            scores.append(abs(Fraction(numerator, 2*height)))
        assert max(scores) == expected == Fraction(isqrt(8*height*height), height)
        assert expected**2 == 8 - Fraction(4, height*height)
        atoms = [Fraction(1, 2) + Fraction(readout(seed, matrix), 4*height) for matrix in readouts]
        records.append({"seed": [m, n], "height": height, "max_abs_chsh": expected,
                        "identity_plus_probabilities": atoms})
    assert [r["height"] for r in records] == [5, 29, 169, 985, 5741, 33461, 195025]
    print(json.dumps({"address_count": len(gates), "gate_group_size": len(group), "rungs": records},
                     default=str, indent=2))


if __name__ == "__main__":
    main()
