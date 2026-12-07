"""Exact two-momentum fixture for compression and Haar-averaged quadratics."""

from collections import defaultdict
from fractions import Fraction


VACUUM = {(0, 0): Fraction(1)}


def field(state, *, velocity=False):
    result = defaultdict(Fraction)
    for occupation, value in state.items():
        for mode in (0, 1):
            creation = list(occupation)
            creation[mode] += 1
            if velocity:
                result[tuple(creation)] += value / 2
            else:
                result[tuple(creation)] += value
            if occupation[mode]:
                removal = list(occupation)
                removal[mode] -= 1
                coefficient = value * occupation[mode]
                result[tuple(removal)] += -coefficient / 2 if velocity else coefficient
    return dict(result)


def project(state):
    """Haar averaging of a vector keeps equal positive and negative occupations."""
    return {key: value for key, value in state.items() if key[0] == key[1] and value}


def square(state):
    # Each of the two momentum oscillators contributes unit vacuum covariance.
    result = field(field(state))
    for key, coefficient in state.items():
        result[key] = result.get(key, 0) - 2 * coefficient
    return project(result)


def squeeze_without_i(state):
    """The real coefficients of the symmetrized field-velocity operator divided by i."""
    first = field(field(state, velocity=True))
    second = field(field(state), velocity=True)
    return project({
        key: (first.get(key, 0) + second.get(key, 0)) / 2
        for key in first.keys() | second.keys()
    })


def main():
    assert project(field(VACUUM)) == {}
    assert project(field(field(VACUUM))) == {(0, 0): 2, (1, 1): 2}
    assert square(VACUUM) == {(1, 1): 2}
    assert squeeze_without_i(VACUUM) == {(1, 1): 1}
    commutator_over_i = (
        square(squeeze_without_i(VACUUM))[(0, 0)]
        - squeeze_without_i(square(VACUUM))[(0, 0)]
    )
    assert commutator_over_i == 4
    print("Linear compression is zero, opposite-momentum pair survives, commutator is 4i.")


if __name__ == "__main__":
    main()
