"""Exact feasibility checks for side registers encoded by carried clocks."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def congruence(matrix, change):
    dimension = len(matrix)
    return tuple(
        tuple(sum(change[u][i] * matrix[u][v] * change[v][j]
                  for u in range(dimension) for v in range(dimension))
              for j in range(dimension))
        for i in range(dimension)
    )


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def trace_one(matrix):
    mass = trace(matrix)
    return tuple(tuple(entry / mass for entry in row) for row in matrix)


def determinant2(matrix):
    return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]


def relative_trace(first, second):
    a, b = first[0]
    _, d = first[1]
    x, y = second[0]
    _, z = second[1]
    return (d * x - 2 * b * y + a * z) / determinant2(first)


def expectation(matrix, ray):
    return sum(x * matrix[i][j] * y for i, x in enumerate(ray) for j, y in enumerate(ray))


def verify_povm(states, low_ray, high_ray, odds, labels, rows, targets):
    ratios = [expectation(states[0], ray) / expectation(states[1], ray)
              for ray in (low_ray, high_ray)]
    low, high = ratios
    assert 0 < low and high >= odds**2 * low
    high_weight = (odds**2 * low - low) / (high - low)
    assert 0 <= high_weight <= 1
    low_norm, high_norm = (expectation(states[1], ray) for ray in (low_ray, high_ray))

    # Each effect is a positive combination of ray projectors, with a common
    # scale chosen so that their sum has trace one and hence is at most identity.
    effects = (
        ((Q(1) / low_norm, low_ray),),
        (((1 - high_weight) / (odds * low_norm), low_ray),
         (high_weight / (odds * high_norm), high_ray)),
    )
    combined_trace = sum(coefficient * sum(x * x for x in ray)
                         for terms in effects for coefficient, ray in terms)
    assert combined_trace > 0 and all(coefficient >= 0 for terms in effects for coefficient, _ in terms)
    probabilities = tuple(
        tuple(sum(coefficient * expectation(state, ray) for coefficient, ray in terms)
              / combined_trace for terms in effects)
        for state in states
    )
    for matching, opposite in ((probabilities[0][0], probabilities[0][1]),
                               (probabilities[1][1], probabilities[1][0])):
        assert 0 < matching and opposite == odds * matching

    successes = []
    for (spin, _), row, target in zip(labels, rows, targets):
        accepted = tuple(mass * probabilities[spin][measured_spin]
                         for (measured_spin, _), mass in zip(labels, row))
        success = sum(accepted)
        assert 0 < success <= 1
        assert tuple(mass / success for mass in accepted) == target
        successes.append(success)
    return min(successes)


def main():
    prior = Path(__file__).resolve().parent.parent / "walsh-state-selected-clock"
    walsh = run_path(str(prior / "walsh_state_selected_clock.py"))
    labels = walsh["LABELS"]
    eta = Q(1, 2)
    odds = (2 - eta) / eta
    rows = tuple(walsh["pinched_walsh_row"](label, eta) for label in labels)
    targets = tuple(walsh["whiten"](row) for row in rows)

    base = ((Q(1), Q(0)), (Q(0), Q(1, 3)))
    threshold = odds + 1 / odds - 2
    assert threshold == Q(4, 3)
    profiles = ((Q(1, 3), Q(1, 3), False), (Q(2, 3), threshold, True), (Q(1), Q(3), True))
    for offset, expected_q, expected_feasible in profiles:
        carried = congruence(base, ((Q(1), -offset), (Q(0), Q(1))))
        q = relative_trace(base, carried) - 2
        assert q == expected_q == 3 * offset**2
        assert determinant2(base) == determinant2(carried)
        change = ((Q(2), Q(1, 5)), (Q(0), Q(1)))
        changed_base = congruence(base, change)
        changed_carried = congruence(carried, change)
        assert relative_trace(changed_base, changed_carried) - 2 == q
        assert determinant2(changed_carried) / determinant2(changed_base) == 1
        feasible = q >= threshold
        assert feasible == expected_feasible
        print(f"shear difference {offset}, q={q}, feasible={feasible}")
        if feasible:
            states = tuple(trace_one(matrix) for matrix in (base, carried))
            success = verify_povm(states, (1, -3), (1, 1), odds, labels, rows, targets)
            print(f"  fixed-POVM worst-label success {success}")

    bridge_base = ((Q(1), Q(0)), (Q(0), Q(3, 16)))
    clocks = tuple(congruence(bridge_base, ((Q(1), -z), (Q(0), Q(1))))
                   for z in (-Q(1, 4), Q(1, 4)))
    assert relative_trace(*clocks) - 2 == threshold
    assert tuple(map(trace_one, clocks)) == (
        ((Q(4, 5), Q(1, 5)), (Q(1, 5), Q(1, 5))),
        ((Q(4, 5), -Q(1, 5)), (-Q(1, 5), Q(1, 5))),
    )
    print("Recovered the two qubit side states of the efficiency separation.")

    diagonal_states = (
        ((Q(1, 13), 0, 0), (0, Q(2, 13), 0), (0, 0, Q(10, 13))),
        ((Q(1, 3), 0, 0), (0, Q(1, 3), 0), (0, 0, Q(1, 3))),
    )
    success = verify_povm(diagonal_states, (1, 0, 0), (0, 0, 1), odds, labels, rows, targets)
    print(f"dimension-three fixed-POVM worst-label success {success}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
