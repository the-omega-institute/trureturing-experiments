"""Exact equal-trace observer, whitening and visibility checks."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

EXPERIMENTS = Path(__file__).resolve().parent.parent
SIDE = run_path(str(EXPERIMENTS / "walsh-quantum-side-clock" / "walsh_quantum_side_clock.py"))
CARRIED = run_path(str(EXPERIMENTS / "walsh-carried-clock" / "walsh_carried_clock.py"))
WALSH = run_path(str(EXPERIMENTS / "walsh-state-selected-clock" / "walsh_state_selected_clock.py"))
IDENTITY = SIDE["IDENTITY"]
scale = SIDE["scale"]
difference = SIDE["difference"]
positive = SIDE["positive_semidefinite"]
expectation = SIDE["trace_product"]
congruence = CARRIED["congruence"]
relative_trace = CARRIED["relative_trace"]
trace = CARRIED["trace"]
trace_one = CARRIED["trace_one"]
determinant = CARRIED["determinant2"]


def check_all_labels(states, effects, eta, expected):
    probabilities = tuple(tuple(expectation(state, effect) for effect in effects) for state in states)
    for label in WALSH["LABELS"]:
        true_spin = label[0]
        row = WALSH["pinched_walsh_row"](label, eta)
        accepted = tuple(
            mass * probabilities[true_spin][measured_spin]
            for (measured_spin, _), mass in zip(WALSH["LABELS"], row)
        )
        success = sum(accepted)
        assert success == expected
        assert tuple(mass / success for mass in accepted) == WALSH["whiten"](row)


def check_threshold(clocks, eta, answers):
    odds = (2 - eta) / eta
    clocks_trace = trace(clocks[0])
    assert clocks_trace == trace(clocks[1])
    states = tuple(map(trace_one, clocks))
    first, second = states
    x, z = 2 * first[0][1], first[0][0] - first[1][1]
    assert first == congruence(second, ((1, 0), (0, -1)))
    assert x > 0
    b_squared = x*x + z*z
    assert determinant(first) == determinant(second) == (1 - b_squared) / 4

    q = relative_trace(*clocks) - 2
    assert q == relative_trace(*states) - 2
    assert q == 4*x*x / (1 - b_squared) == odds + 1 / odds - 2

    projectors = []
    for spin in (0, 1):
        slack = difference(states[spin], scale(1 / odds, states[1 - spin]))
        assert positive(slack) and determinant(slack) == 0 and trace(slack) > 0
        projected = difference(IDENTITY, trace_one(slack))
        assert positive(projected) and trace(projected) == 1 and determinant(projected) == 0
        assert expectation(slack, projected) == 0
        projectors.append(projected)

    assert expectation(*projectors) == z*z
    side_first_factor = 1 / (1 + abs(z))
    scaled = tuple(scale(side_first_factor, projector) for projector in projectors)
    remainder = difference(difference(IDENTITY, scaled[0]), scaled[1])
    assert positive(remainder) and determinant(remainder) == 0
    increased = tuple(scale(side_first_factor + Q(1, 100), projector) for projector in projectors)
    assert not positive(difference(difference(IDENTITY, increased[0]), increased[1]))

    joint = (1 - b_squared) / 2
    side_first = joint * side_first_factor
    visibility_squared = z*z / b_squared
    assert joint == 2 * (1 - visibility_squared) / (q + 4 * (1 - visibility_squared))
    assert (joint, side_first, visibility_squared) == answers
    check_all_labels(states, projectors, eta, joint)
    check_all_labels(states, scaled, eta, side_first)
    print(
        f"All eight labels at η={eta} have joint success {joint}, "
        f"side-first success {side_first}, and maximum squared visibility {visibility_squared}."
    )


def check_observer_calibration():
    clocks = tuple(((Q(5, 4), sign*Q(3, 4)), (sign*Q(3, 4), Q(5, 4))) for sign in (1, -1))
    eta = Q(2, 5)
    assert all(determinant(clock) == 1 for clock in clocks)
    check_threshold(clocks, eta, (Q(8, 25), Q(8, 25), Q(0)))
    boosted = tuple(scale(Q(1, 3), congruence(clock, ((3, 0), (0, 1)))) for clock in clocks)
    assert boosted == tuple(((Q(15, 4), sign*Q(3, 4)),
                             (sign*Q(3, 4), Q(5, 12))) for sign in (1, -1))
    assert all(determinant(clock) == 1 for clock in boosted)
    check_threshold(boosted, eta, (Q(72, 625), Q(8, 125), Q(400, 481)))

    moving_observer = ((Q(1, 3), 0), (0, Q(3)))
    assert determinant(moving_observer) == 1
    active_traces = tuple(relative_trace(moving_observer, clock) for clock in clocks)
    assert active_traces == tuple(map(trace, boosted))
    # A common passive coordinate change preserves the observer's trace weights.
    change = ((Q(1), Q(2, 3)), (Q(0), Q(1)))
    new_observer = congruence(moving_observer, change)
    for clock, weight in zip(clocks, active_traces):
        assert relative_trace(new_observer, congruence(clock, change)) == weight
    print("Both physical observers see equal traces, which are preserved in passive coordinates.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_observer_calibration()
    prior_states = tuple(
        scale(Q(1, 5), ((4, sign), (sign, 1))) for sign in (1, -1)
    )
    check_threshold(prior_states, Q(1, 2), (Q(6, 25), Q(3, 20), Q(9, 13)))
