"""Exact third Magnus and Dyson coefficients on finite occupation states.

Run with Python 3. An optional argument selects the pinned #2226 Wick replay.
The direct exponential calculation keeps all reachable intermediate sectors.
"""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from math import factorial
from pathlib import Path
from runpy import run_path


WICK_SHA = "b7d6c41ead11c1821b566ee9a384d8cd6fc7ddca305a2f1c02fe58ed2556cb75"


def series_action(wick, segments, order, state):
    """Apply [lambda^order] of the ordered product of segment exponentials."""
    action, add = wick["action"], wick["add"]
    series = [{state: wick["Number"](Q(1))}] + [{} for _ in range(order)]
    for degree, generator in segments:
        updated = [{} for _ in series]
        for initial_order, vector in enumerate(series):
            term = vector
            for power, column in enumerate(range(initial_order, order + 1, degree)):
                updated[column] = add((updated[column], 1), (term, Q(1, factorial(power))))
                if column + degree <= order:
                    term = action(generator, term)
        series = updated
    return series


def coefficients_on_state(wick, p, q, second_correction, omega_two, omega_three, cubic, source):
    add, action, imaginary = wick["add"], wick["action"], wick["I"]
    X = add((p, -1 * imaginary))
    Y = add((q, -1 * imaginary))
    Z = add((second_correction, -1 * imaginary))
    first_magnus = add((X, 1), (Y, 1))
    segments = ((1, X), (1, Y), (2, Z))

    initial, first, second, third = series_action(wick, segments, 3, source)
    assert first == action(first_magnus, initial)
    first_squared = action(first_magnus, first)
    direct_second = add((second, 1), (first_squared, Q(-1, 2)))
    assert direct_second == action(omega_two, initial)

    direct_third = add(
        (third, 1),
        (action(first_magnus, direct_second), Q(-1, 2)),
        (action(omega_two, first), Q(-1, 2)),
        (action(first_magnus, first_squared), Q(-1, 6)),
    )
    assert direct_third == action(omega_three, initial)

    # The third Hamiltonian has -i Q3 = -Omega3|_3.
    third_correction = add((cubic, -1 * imaginary))
    assert wick["adjoint"](third_correction) == third_correction
    final = series_action(wick, (*segments, (3, add((third_correction, -1 * imaginary)))), 3, source)
    assert final[:3] == [initial, first, second]
    assert final[3] == add((third, 1), (action(cubic, initial), -1))
    removed_history = add((third, 1), (direct_third, -1))
    return add((final[3], 1), (removed_history, -1))


def check_magnus(wick):
    add, normal_product = wick["add"], wick["normal_product"]
    degree_part, adjoint, imaginary = wick["degree_part"], wick["adjoint"], wick["I"]

    def comm(left, right):
        return add((normal_product(left, right), 1), (normal_product(right, left), -1))

    quintics, cubics, projected = {}, {}, {}
    probes = ((), (1,), (2, 2), (-2, 1, 1), (-2, -1, 1, 2))
    for cutoff in (2, 3, 4, 5, 6):
        p, q = wick["cubics"](cutoff)
        second_commutator = comm(q, p)
        low = add(
            (degree_part(second_commutator, 0, cutoff), 1),
            (degree_part(second_commutator, 2, cutoff), 1),
        )
        second_correction = add((low, Q(1, 2) * imaginary))
        assert second_correction == adjoint(second_correction)
        omega_two = add((second_commutator, Q(-1, 2)), (second_correction, -1 * imaginary))
        assert omega_two == add((degree_part(second_commutator, 4, cutoff), Q(-1, 2)))

        bare = add((comm(q, second_commutator), Q(1, 12) * imaginary),
                   (comm(p, second_commutator), Q(-1, 12) * imaginary))
        cross = add((comm(second_correction, add((p, 1), (q, 1))), Q(-1, 2)))
        assert {len(a) + len(b) for a, b in cross} == {3}
        omega_three = add((bare, 1), (cross, 1))
        assert adjoint(omega_three) == add((omega_three, -1))
        assert {len(a) + len(b) for a, b in omega_three} == {3, 5}
        assert all(sum(a) == sum(b) for a, b in omega_three)
        cubic = degree_part(omega_three, 3, cutoff)
        quintic = degree_part(omega_three, 5, 2)
        quintics[cutoff] = quintic
        cubics[cutoff] = degree_part(omega_three, 3, 2)

        for source in probes:
            result = coefficients_on_state(wick, p, q, second_correction, omega_two, omega_three, cubic, source)
            external = {state: value for state, value in result.items() if all(abs(mode) <= 2 for mode in state)}
            assert external == wick["action"](quintic, {source: wick["Number"](Q(1))})
            projected[cutoff, source] = external

        print(f"R={cutoff}, projected Wick degree-five terms={len(quintic)}, "
              f"projected cubic terms={len(cubics[cutoff])}.")

    assert quintics[2] != quintics[4]
    assert quintics[4] == quintics[5] == quintics[6]
    assert cubics[4] != cubics[5] and cubics[5] != cubics[6]
    assert all(projected[4, source] == projected[5, source] == projected[6, source] for source in probes)
    assert any(projected[4, source] for source in probes)
    print("Exact exponential ladders verify the third Magnus coefficient and both counterterm signs.")
    print("The projected quintic stabilizes after the cubic subtraction.")


def main():
    adjacent = Path(__file__).resolve().parent.parent
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "wick_replay", nargs="?", type=Path,
        default=adjacent / "marked-radiation-weak-second-order/ch39-marked-radiation-weak-second-order.py",
    )
    source = parser.parse_args().wick_replay
    assert sha256(source.read_bytes()).hexdigest() == WICK_SHA
    check_magnus(run_path(str(source)))


if __name__ == "__main__":
    main()
