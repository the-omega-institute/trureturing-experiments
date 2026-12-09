"""Exact recursive Wick subtraction and vacuum coefficient growth.

Run with Python 3. The optional argument selects the pinned #2226 Wick
algebra. Two momentum-conserving triplets share a mode. All occupations
reached by the formal orders under test are retained.
"""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement
from math import factorial
from pathlib import Path
from runpy import run_path


WICK_SHA = "b7d6c41ead11c1821b566ee9a384d8cd6fc7ddca305a2f1c02fe58ed2556cb75"
TRIPLE = tuple(sorted(((1, 0), (0, 1), (-1, -1))))
OTHER = tuple(sorted(((1, 0), (0, 2), (-1, -2))))
ORDER = 5


def momentum(modes):
    return tuple(sum(mode[axis] for mode in modes) for axis in range(2))


def field_degree(word):
    return len(word[0]) + len(word[1])


def fixture(wick):
    Number, add, adjoint = wick["Number"], wick["add"], wick["adjoint"]
    early = {
        (TRIPLE, ()): Number(Fraction(2, 3), Fraction(1, 5)),
        (OTHER, ()): Number(Fraction(1, 4), Fraction(0)),
    }
    late = {
        (TRIPLE, ()): Number(Fraction(1, 7), Fraction(-3, 5)),
        (OTHER, ()): Number(Fraction(0), Fraction(1, 3)),
    }
    return [
        (1, add((creator, -1 * wick["I"]), (adjoint(creator), -1 * wick["I"])))
        for creator in (early, late)
    ]


def series_product(wick, left, right, order):
    add, normal_product = wick["add"], wick["normal_product"]
    return [
        add(*[
            (normal_product(left[j], right[n - j]), 1)
            for j in range(n + 1) if left[j] and right[n - j]
        ])
        for n in range(order + 1)
    ]


def series_exponential(wick, exponent, order):
    unit = {((), ()): wick["Number"](Fraction(1))}
    power = [unit] + [{} for _ in range(order)]
    result = list(power)
    for n in range(1, order + 1):
        power = series_product(wick, exponent, power, order)
        result = [wick["add"]((a, 1), (b, Fraction(1, factorial(n)))) for a, b in zip(result, power)]
    return result


def factor_series(wick, order, degree, generator):
    exponent = [{} for _ in range(order + 1)]
    if degree <= order:
        exponent[degree] = generator
    return series_exponential(wick, exponent, order)


def recursive_subtractions(wick, segments, order):
    add, adjoint = wick["add"], wick["adjoint"]
    unit = {((), ()): wick["Number"](Fraction(1))}
    transfer = [unit] + [{} for _ in range(order)]
    for degree, generator in segments:
        transfer = series_product(wick, factor_series(wick, order, degree, generator), transfer, order)
    logarithm = [{} for _ in transfer]
    corrected_segments = list(segments)
    profile = []
    for n in range(1, order + 1):
        known = series_exponential(wick, logarithm[:n + 1], n)[n]
        coefficient = add((transfer[n], 1), (known, -1))
        assert coefficient
        assert adjoint(coefficient) == add((coefficient, -1))
        assert all(
            momentum(creators) == momentum(annihilators)
            for creators, annihilators in coefficient
        )
        assert all(
            field_degree(word) <= n + 2 and field_degree(word) % 2 == n % 2
            for word in coefficient
        )
        removed = {word: value for word, value in coefficient.items() if field_degree(word) < n + 2}
        if n in (2, 4):
            assert ((), ()) in removed
        if n == 3:
            assert removed and all(field_degree(word) == 3 for word in removed)
        generator = add((removed, -1))
        hamiltonian = add((generator, wick["I"]))
        assert hamiltonian == adjoint(hamiltonian)
        retained = add((coefficient, 1), (removed, -1))
        assert retained and all(field_degree(word) == n + 2 for word in retained)

        if removed:
            transfer = series_product(wick, factor_series(wick, order, n, generator), transfer, order)
            corrected_segments.append((n, generator))
        logarithm[n] = retained
        reconstructed = series_exponential(wick, logarithm[:n + 1], n)
        assert reconstructed == transfer[:n + 1]
        profile.append((n, sorted({field_degree(word) for word in coefficient}), len(removed), len(retained)))
    return corrected_segments, transfer, logarithm, profile


def direct_series(wick, segments, order, state):
    series = [{state: wick["Number"](Fraction(1))}] + [{} for _ in range(order)]
    for degree, generator in segments:
        updated = [{} for _ in series]
        for initial_order, vector in enumerate(series):
            action = vector
            for power, column in enumerate(range(initial_order, order + 1, degree)):
                updated[column] = wick["add"](
                    (updated[column], 1), (action, Fraction(1, factorial(power)))
                )
                if column + degree <= order:
                    action = wick["action"](generator, action)
        series = updated
    return series


def inner(wick, left, right):
    inner_product = wick["ZERO"]
    for state in left.keys() & right.keys():
        inner_product += (
            left[state].conjugate() * right[state] * wick["occupation_norm_factor"](state)
        )
    return inner_product


def check_actions_and_unitarity(wick, segments, transfer):
    adjoint_series = [wick["adjoint"](coefficient) for coefficient in transfer]
    assert series_product(wick, adjoint_series, transfer, ORDER) == [transfer[0]] + [{}] * ORDER
    assert series_product(wick, transfer, adjoint_series, ORDER) == [transfer[0]] + [{}] * ORDER
    probes = ((), (TRIPLE[0],), TRIPLE, OTHER, tuple(sorted(TRIPLE[:2] + OTHER[:2])))
    trajectories = {}
    for state in probes:
        direct = direct_series(wick, segments, ORDER, state)
        initial = {state: wick["Number"](Fraction(1))}
        assert direct == [wick["action"](coefficient, initial) for coefficient in transfer]
        trajectories[state] = direct
    count = 0
    for left, left_series in trajectories.items():
        for right, right_series in trajectories.items():
            for order in range(ORDER + 1):
                total = wick["ZERO"]
                for j in range(order + 1):
                    total += inner(wick, left_series[j], right_series[order - j])
                expected = wick["occupation_norm_factor"](left) if order == 0 and left == right else 0
                assert total == wick["Number"](Fraction(expected))
                count += 1
    print(f"Both formal unitarity products and {count} exact ladder identities agree.")


def check_vacuum_growth(wick, transfer, logarithm):
    sole = [
        triple for triple in combinations_with_replacement(TRIPLE, 3)
        if momentum(triple) == (0, 0)
    ]
    assert sole == [TRIPLE]
    determinant = TRIPLE[0][0] * TRIPLE[1][1] - TRIPLE[0][1] * TRIPLE[1][0]
    assert determinant
    coefficient = logarithm[1][TRIPLE, ()]
    squared = (coefficient.conjugate() * coefficient).real
    assert squared > 0
    power = wick["Number"](Fraction(1))
    for n in range(1, ORDER + 1):
        power *= coefficient
        state = tuple(sorted(TRIPLE * n))
        on_vacuum = transfer[n][state, ()]
        assert on_vacuum == power * Fraction(1, factorial(n))
        normalized_squared = (on_vacuum.conjugate() * on_vacuum).real
        normalized_squared *= wick["occupation_norm_factor"](state)
        assert normalized_squared == squared**n * factorial(n)
        assert max(len(creators) for creators, annihilators in transfer[n] if not annihilators) == 3 * n
        print(f"Order {n}, {3*n} target particles, squared coefficient / |t|^(2n) = {factorial(n)}.")
    print(f"The squared witness has successive ratio |t|^2 (n+1), with |t|^2={squared}.")


def main():
    adjacent = Path(__file__).resolve().parent.parent
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "wick_replay", nargs="?", type=Path,
        default=adjacent / "marked-radiation-weak-second-order/ch39-marked-radiation-weak-second-order.py",
    )
    source = parser.parse_args().wick_replay
    assert sha256(source.read_bytes()).hexdigest() == WICK_SHA
    wick = run_path(str(source))
    segments, transfer, logarithm, profile = recursive_subtractions(wick, fixture(wick), ORDER)
    for n, degrees, removed, retained in profile:
        print(f"Order {n}, input Wick degrees {degrees}, removed {removed}, retained {retained}.")
    check_actions_and_unitarity(wick, segments, transfer)
    check_vacuum_growth(wick, transfer, logarithm)


if __name__ == "__main__":
    main()
