from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path


native = run_path(str(Path(__file__).with_name("orthogonal-native-axial-prime-recovery-replay.py")))
cell_table = native["cell_table"]
dot = native["dot"]
pulse_coefficients = native["pulse_coefficients"]
catalogue = native["catalogue"]

mountings = (
    ((4, -4, -4, -1), (0, 0, 0, 1), (2, 13, 21, 25, 28, 31)),
    ((4, -4, -1, -4), (0, 0, 1, 0), (4, 8, 13, 14, 19, 28)),
    ((4, 4, -4, -1), (0, 0, 0, 1), (7, 11, 13, 14, 16, 31)),
    ((4, 4, -1, 4), (0, 0, 1, 0), (1, 14, 22, 26, 28, 31)),
    ((0, 1, -3, -2), (0, -5, 1, -4), (6, 10, 12, 15, 17, 30)),
    ((0, 1, -3, 2), (0, -5, 1, 4), (3, 5, 6, 15, 23, 24)),
    ((1, 0, -3, -2), (-5, 0, 1, -4), (0, 15, 23, 27, 29, 30)),
    ((1, 0, -2, 3), (-5, 0, -4, -1), (6, 9, 18, 20, 23, 30)),
)


def main():
    seen = set()
    weights = {address: Fraction(address + 1, sum(range(1, 65))) for address in range(64)}
    once_recovered = {}
    twice_recovered = {}
    for start, axis, pairs in mountings:
        norm = dot(start, start)
        cells = cell_table(start)
        accepted = {gate for row in cells.values() for gate in row}
        assert accepted == set(pairs) | {address ^ 63 for address in pairs}
        assert len(cells) == 12 and all(len(row) == 1 for row in cells.values())
        expected_parity, axis_norm, expected_gap = {
            49: (1, 1, Fraction(2, 49)),
            14: (0, 42, Fraction(1, 14)),
        }[norm]
        assert dot(axis, axis) == axis_norm
        assert all(bin(address).count("1") % 2 == expected_parity for address in accepted)
        d2 = min(sum((a - b)**2 for a, b in zip(x, y)) for x, y in combinations(cells, 2))
        assert Fraction(d2, 4 * norm) == expected_gap
        for address, (left, right) in enumerate(catalogue):
            q = native["action"](left, right, start)
            twice = native["action"](left, right, q)
            assert twice == native["action"](*catalogue[address ^ 63], start)
            observed = dot(start, q) / norm
            if address in accepted:
                assert observed == Fraction(1, 2)
                x, tangent, quadratic = pulse_coefficients(start, left, right)
                profile = tuple(dot(axis, vector) for vector in (x, tangent, quadratic))
                if norm == 49:
                    assert profile in ((-1, -8, -1), (-1, 8, -1))
                else:
                    assert profile in ((0, -28, 0), (0, 28, 0))
            else:
                assert abs(observed - Fraction(1, 2)) >= Fraction(1, 2 * norm)
        # Read both distributions by pushing the same law through the two protocols.
        once_cells, twice_cells = {None: Fraction(0)}, {None: Fraction(0)}
        for address, probability in weights.items():
            target = address if address in accepted else None
            repeated_target = address ^ 63 if target is not None else None
            once_cells[target] = once_cells.get(target, 0) + probability
            twice_cells[repeated_target] = twice_cells.get(repeated_target, 0) + probability
        assert sum(once_cells.values()) == sum(twice_cells.values()) == 1
        for address in accepted:
            assert once_recovered.setdefault(address, once_cells[address]) == once_cells[address]
            assert twice_recovered.setdefault(address, twice_cells[address]) == twice_cells[address]
        seen.update(accepted)
    assert seen == set(range(64))
    assert once_recovered == weights
    assert twice_recovered == {address: weights[address ^ 63] for address in weights}
    print("PASS: eight regular mountings, 64 recovered probabilities, and both calibrated error margins.")


if __name__ == "__main__":
    main()
