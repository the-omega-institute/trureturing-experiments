"""Check the cube selections used for the uniform acute-word bound."""

from itertools import combinations, product
from pathlib import Path
import importlib.util

spec = importlib.util.spec_from_file_location(
    "clock", Path(__file__).with_name("zero-pis-four-call-clock-lattice.py")
)
clock = importlib.util.module_from_spec(spec)
spec.loader.exec_module(clock)


def parity(vertex):
    return vertex[0] * vertex[1] * vertex[2]


def negate(vertex):
    return tuple(-x for x in vertex)


def quotient(left, right):
    numerator = clock.multiply((1, *left), clock.conjugate((1, *right)))
    assert all(value % 4 == 0 for value in numerator)
    return tuple(value // 4 for value in numerator)


def verify_selection(selected):
    quotients = [quotient(left, right) for left, right in combinations(selected, 2)
                 if parity(left) == parity(right)]
    a, b = next((a, b) for a, b in combinations(quotients, 2)
                if sum(x*y for x, y in zip(a, b)) == 0)
    generators = {clock.ONE, a, b, clock.conjugate(a), clock.conjugate(b)}
    products = {clock.multiply(left, right) for left, right in product(generators, repeat=2)}
    assert len(products) == 8
    assert all(sum(abs(x) for x in q) == 1 for q in products)


def main():
    vertices = tuple(product((-1, 1), repeat=3))
    representatives = [v for v in vertices if v[0] > 0]
    for selected in product(*[(v, negate(v)) for v in representatives]):
        verify_selection(selected)
    for aligned in vertices:
        selected = tuple(v for v in vertices if sum(x*y for x, y in zip(v, aligned)) == 1)
        assert len(selected) == 3
        verify_selection(selected)
    print("All 16 antipodal selections and 8 aligned selections give coordinate units.")


if __name__ == "__main__":
    main()
