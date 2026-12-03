"""Compare the fixed lattice probe with the unit-rotor divisibility table."""

from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from math import gcd
from pathlib import Path


def run():
    # The earlier frame replay defines the actual ordered central vertices.
    spec = spec_from_file_location("polar_order", Path(__file__).with_name("polar-order.py"))
    previous = module_from_spec(spec)
    spec.loader.exec_module(previous)
    basis = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    center = basis
    count = 0
    for m in range(1, 9):
        for _ in range(6):
            center = previous.child(center, 3)
        D = 64**m
        b = (D-1)//3
        assert center == tuple(tuple(b+v for v in axis) for axis in basis)
        assert gcd(b, D) == 1
        cases = set(range(1, 257))
        cases.update((D-1, D, D+1, D+2, 2*D+1, D*D+1))
        for n in sorted(cases):
            columns = tuple((x+3*n*(y+z), y, z) for x, y, z in center)
            a, h, c = columns
            adj = (previous.cross(h, c), previous.cross(c, a), previous.cross(a, h))
            det = previous.dot(a, adj[0])
            assert det == D
            root_probe = (2, 1, 0)
            numerators = tuple(previous.dot(row, root_probe) for row in adj)
            denominator = D//gcd(D, *numerators)
            assert denominator == D//gcd(D, n-1)
            selected = next(j for j in range(6*m, -1, -1) if (n-1) % (2**j) == 0)
            assert D//(2**selected) == denominator
            assert (selected == 6*m) == (n % D == 1)
            count += 1
        slope = Fraction(1, 3) - Fraction((2*D+1)*(D+1), (2*(D-1))**2+2*(2*D+1)**2)
        assert slope == Fraction((2*D-1)*(D-1), 6*(2*D*D+1)) > 0
    print(f"8 central depths, {count} integer probes and ordered divisor scans")


if __name__ == "__main__":
    run()
