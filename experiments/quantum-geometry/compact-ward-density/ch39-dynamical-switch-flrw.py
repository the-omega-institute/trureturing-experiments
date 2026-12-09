"""Exact Taylor replay for a dynamical scalar gate in flat FLRW."""

from fractions import Fraction as Q

ORDER = 10


def product(left, right):
    return [sum(left[j] * right[n - j] for j in range(n + 1))
            for n in range(ORDER + 1)]


def linear(*terms):
    return [sum(weight * values[n] for weight, values in terms)
            for n in range(ORDER + 1)]


def gradient(state, sign):
    switch, donor, pointer, vs, vc, vp, hubble, scale = state
    s2 = product(switch, switch)
    residual = linear((1, donor), (-sign, product(s2, pointer)))
    rates2 = linear((1, product(vs, vs)), (1, product(vc, vc)), (1, product(vp, vp)))
    return (
        vs, vc, vp,
        linear((-3, product(hubble, vs)), (2 * sign, product(product(switch, pointer), residual))),
        linear((-3, product(hubble, vc)), (-1, residual)),
        linear((-3, product(hubble, vp)), (sign, product(s2, residual)), (-1, pointer)),
        linear((-Q(3, 2), rates2)),
        product(hubble, scale),
    )


def solution(sign):
    initial = (0, 1, 0, 1, 0, 0, 1, 1)
    state = [[Q(value)] + [Q(0)] * ORDER for value in initial]
    for n in range(ORDER):
        for series, rhs in zip(state, gradient(state, sign)):
            series[n + 1] = rhs[n] / (n + 1)
    return state


def stress_and_constraint(state, sign):
    switch, donor, pointer, vs, vc, vp, hubble, _ = state
    residual = linear((1, donor), (-sign, product(product(switch, switch), pointer)))
    kinetic = linear((Q(1, 2), product(vs, vs)), (Q(1, 2), product(vc, vc)),
                     (Q(1, 2), product(vp, vp)))
    potential = linear((Q(1, 2), product(residual, residual)),
                       (Q(1, 2), product(pointer, pointer)))
    density = linear((1, kinetic), (1, potential))
    pressure = linear((1, kinetic), (-1, potential))
    assert product(hubble, hubble) == density
    scalar_curvature = linear((12, product(hubble, hubble)),
                              (-18, kinetic))
    return density, pressure, kinetic, potential, scalar_curvature


def first_term(series):
    return next(((n, value) for n, value in enumerate(series) if value), None)


def delta(left, right):
    return first_term(linear((1, left), (-1, right)))


def check():
    uncoupled, plus, minus = (solution(sign) for sign in (0, 1, -1))
    for index, (one, other) in enumerate(zip(plus, minus)):
        assert one == linear((-1 if index in (2, 5) else 1, other))
    reference, stress_plus, stress_minus = (
        stress_and_constraint(state, sign)
        for state, sign in ((uncoupled, 0), (plus, 1), (minus, -1))
    )
    assert stress_plus == stress_minus
    assert first_term(uncoupled[2]) is None
    assert first_term(plus[2]) == (4, Q(1, 12))
    assert first_term(minus[2]) == (4, Q(-1, 12))
    quantities = (
        ("switch velocity", delta(plus[3], uncoupled[3]), (6, Q(1, 36))),
        ("donor velocity", delta(plus[4], uncoupled[4]), (7, Q(1, 84))),
        ("Hubble rate", delta(plus[6], uncoupled[6]), (7, Q(-1, 28))),
        ("scale factor", delta(plus[7], uncoupled[7]), (8, Q(-1, 224))),
        ("density", delta(stress_plus[0], reference[0]), (7, Q(-1, 14))),
        ("pressure", delta(stress_plus[1], reference[1]), (6, Q(1, 6))),
        ("kinetic energy", delta(stress_plus[2], reference[2]), (6, Q(1, 12))),
        ("potential energy", delta(stress_plus[3], reference[3]), (6, Q(-1, 12))),
        ("scalar curvature", delta(stress_plus[4], reference[4]), (6, Q(-3, 2))),
    )
    print("Plus and minus pointers start at +t^4/12 and -t^4/12.")
    for label, observed, expected in quantities:
        assert observed == expected, (label, observed, expected)
        print(f"{label}: delta starts at ({observed[1]}) t^{observed[0]}")
    print(f"Both signed metrics and stresses agree through degree {ORDER}.")
    print(f"The flat Friedmann constraint holds through degree {ORDER} in all three runs.")


if __name__ == "__main__":
    check()
