"""Enumerate exact unoriented prime-gate readings on A=(1,1,0) and B=(1,1,2)."""
from collections import Counter
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path


axes = ((1, 1, 0), (1, 1, 2))
directory = Path(__file__).resolve().parent
frame = run_path(str(directory / "native-axis-frame.py"))
multiply, conjugate = frame["mul"], frame["conjugate"]
primitive_line = run_path(str(directory / "native-rotation-membership.py"))["ray"]


def norm_shell(prime):
    coordinates = range(-isqrt(prime), isqrt(prime) + 1)
    return {primitive_line(q) for q in product(coordinates, repeat=4)
            if sum(x*x for x in q) == prime}


def reading(q, axis):
    rotated = multiply(multiply(q, (0, *axis)), conjugate(q))
    return primitive_line(rotated[1:])


def check_budget(prime, budget, endpoints):
    first_lines = Counter()
    second_lines = Counter()
    parity_masks = {}
    joint = set()
    for q, parity in endpoints.items():
        first, second = (reading(q, axis) for axis in axes)
        first_lines[first] += 1
        second_lines[second] += 1
        parity_masks[second] = parity_masks.get(second, 0) | (1 << parity)
        joint.add((first, second))
    assert len(joint) == len(endpoints)
    mixed = sum(mask == 3 for mask in parity_masks.values())
    histogram = Counter(second_lines.values())
    if budget == 1:
        assert (len(endpoints), len(second_lines), mixed) == (4*(prime+1)+1, 4*prime, 1)
    else:
        assert len(endpoints) == 4 + 4*(prime+1)*(prime**budget-1)//(prime-1)
        assert set(first_lines.values()) == {2}
        assert len(second_lines) == 4*prime**budget
        assert mixed == 4*prime**(budget-1)
        distribution = {2*budget+1: 4}
        for distance in range(1, budget+1):
            distribution[2*(budget-distance)+1] = 4*(prime-1)*prime**(distance-1)
        assert histogram == distribution
    print(prime, budget, len(endpoints), len(first_lines), len(second_lines), mixed,
          dict(sorted(histogram.items())))


def enumerate_budgets(prime, maximum):
    gates = norm_shell(prime)
    frontier = {(1, 0, 0, 0)}
    endpoints = {(1, 0, 0, 0): 0}
    for budget in range(1, maximum+1):
        new = set()
        parity = budget % 2
        for q in frontier:
            for gate in gates:
                endpoint = primitive_line(multiply(q, gate))
                if endpoint in endpoints:
                    assert endpoints[endpoint] == parity
                else:
                    new.add(endpoint)
        endpoints.update(dict.fromkeys(new, parity))
        check_budget(prime, budget, endpoints)
        frontier = new


if __name__ == "__main__":
    print("prime budget endpoints A-lines B-lines mixed-parity-B-lines B-fiber-sizes")
    enumerate_budgets(5, 5)
    enumerate_budgets(29, 3)
