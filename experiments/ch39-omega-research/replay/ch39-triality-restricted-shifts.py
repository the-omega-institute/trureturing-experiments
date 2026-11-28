"""Compare restricted phase readings with anisotropy and optimal control extensions."""

from itertools import product
from pathlib import Path
from runpy import run_path

phase = run_path(str(Path(__file__).with_name("ch39-triality-flat-lift.py")))["phase"]


def subspaces(fields):
    zero = fields[0]
    spaces = {frozenset([zero]): 0}
    frontier = list(spaces)
    while frontier:
        space = frontier.pop()
        for v in fields:
            if v in space:
                continue
            larger = frozenset(tuple((a + t*b) % 3 for a, b in zip(u, v))
                               for u in space for t in range(3))
            if larger not in spaces:
                spaces[larger] = spaces[space] + 1
                frontier.append(larger)
    return spaces


def check_form(signs, fields, spaces):
    zero = fields[0]
    words = {s: {x: phase(signs, x, s) for x in fields} for s in fields}
    orthogonals = {x: {s for s in fields if sum(c*a*b for c, a, b in zip(signs, x, s)) % 3 == 0}
                   for x in fields}
    isotropic = {x for x in fields if words[zero][x] == 0}
    successful = set()
    predictions = {}
    for controls in spaces:
        kernel = frozenset(x for x in fields if controls <= orthogonals[x])
        signatures = [tuple(words[s][x] for s in controls) for x in fields]
        identifies_zero = signatures.count(signatures[0]) == 1
        assert identifies_zero == (kernel & isotropic == {zero})
        assert (len(set(signatures)) == len(fields)) == (kernel == {zero})
        if identifies_zero:
            successful.add(controls)
        radical = frozenset(x for x in kernel if kernel <= orthogonals[x])
        rank = spaces[kernel] - spaces[radical]
        if rank == 0:
            anisotropic_dimension = 0
        elif rank == 1 or (rank == 2 and kernel & isotropic != radical):
            anisotropic_dimension = 1
        else:
            anisotropic_dimension = 2
        predictions[controls] = spaces[kernel] - anisotropic_dimension
    for controls, predicted in predictions.items():
        minimum = min(spaces[v] - spaces[controls] for v in successful if controls <= v)
        assert minimum == predicted


if __name__ == "__main__":
    for dimension, expected_spaces in enumerate((1, 2, 6, 28, 212)):
        fields = list(product(range(3), repeat=dimension))
        spaces = subspaces(fields)
        assert len(spaces) == expected_spaces
        for negative in range(dimension + 1):
            check_form((-1,)*negative + (1,)*(dimension-negative), fields, spaces)
        print(f"dimension {dimension}: {len(spaces)} control spaces, {dimension+1} diagonal sign patterns")
