"""Exact joint kinetic and Ramsey probabilities for a parity-controlled pointer."""

from fractions import Fraction as Q

I3 = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
PARITY = ((1, 0, 0), (0, 1, 0), (0, 0, -1))
KINETIC_BINS = (
    ((1, 0, 0), (0, 0, 0), (0, 0, 0)),
    ((0, 0, 0), (0, 1, 0), (0, 0, 1)),
)


def tensor(left, right):
    return tuple(
        tuple(left[i][j] * right[k][l]
              for j in range(len(left)) for l in range(len(right)))
        for i in range(len(left)) for k in range(len(right))
    )


def dot_operator(left, effect, right):
    return sum(left[i] * entry * right[j]
               for i, row in enumerate(effect) for j, entry in enumerate(row))


def probability(state, coherence, effect):
    plus, minus = state
    # The vectors are stored with their common factor 1/sqrt(2) omitted.
    # The initial qubit has diagonal weights 1/2 and off-diagonal coherence/2.
    measure = dot_operator(plus, effect, plus) + dot_operator(minus, effect, minus)
    interference = 2 * coherence * dot_operator(plus, effect, minus)
    return Q(measure + interference) / 4


def ramsey_record(state, coherence, parity_correction):
    blocks = range(2)
    result = {}
    for label in blocks:
        projector = KINETIC_BINS[label]
        stress = tensor(((1, 0), (0, 1)), projector)
        flipped_stress = tuple(
            tuple(projector[i][j] * (PARITY[j][j] if parity_correction else 1)
                  for j in range(3))
            for i in range(3)
        )
        spin_flip = tensor(((0, 1), (1, 0)), flipped_stress)
        for result_sign in (-1, 1):
            effect = tuple(tuple(Q(x + result_sign * y, 2) for x, y in zip(a, b))
                           for a, b in zip(stress, spin_flip))
            result[label, result_sign] = probability(state, coherence, effect)
    assert sum(result.values()) == 1 and min(result.values()) >= 0
    return result


def total_variation(first, second):
    assert first.keys() == second.keys()
    return sum(abs(first[key] - second[key]) for key in first) / 2


def kinetic_marginal(record):
    return {label: sum(record[label, sign] for sign in (-1, 1)) for label in range(2)}


def ramsey_marginal(record):
    return {sign: sum(record[label, sign] for label in range(2)) for sign in (-1, 1)}


def check_case(cosine, sine, expected_unresolved, expected_resolved):
    assert cosine**2 + sine**2 == 1
    plus = (1, cosine, sine, 0, 0, 0)
    minus = (0, 0, 0, 1, cosine, -sine)
    state = plus, minus
    results = {(z, corrected): ramsey_record(state, z, corrected)
               for z in (-1, 0, 1) for corrected in (False, True)}
    for record in results.values():
        assert kinetic_marginal(record) == {0: Q(1, 2), 1: Q(1, 2)}
    for z, other in ((1, 0), (1, -1), (-1, 0)):
        first, second = results[z, False], results[other, False]
        contrast = abs(z - other)
        assert total_variation(ramsey_marginal(first), ramsey_marginal(second)) \
            == contrast * expected_unresolved
        assert total_variation(first, second) == contrast * expected_resolved
        assert total_variation(results[z, True], results[other, True]) == Q(contrast, 2)
    print(f"sin={sine!s:>3}  TV(kinetic)=0  TV(Ramsey)={expected_unresolved}"
          f"  TV(kinetic,Ramsey)={expected_resolved}  TV(corrected)=1/2")


if __name__ == "__main__":
    check_case(Q(1), Q(0), Q(1, 2), Q(1, 2))
    check_case(Q(3, 5), Q(4, 5), Q(9, 50), Q(8, 25))
    check_case(Q(0), Q(1), Q(0), Q(1, 2))
