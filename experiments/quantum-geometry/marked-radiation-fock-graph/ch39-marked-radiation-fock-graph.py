"""Exact finite occupation and symmetric-tensor checks for the cubic graph.

Run with Python 3. The fixture uses signed scalar momentum modes, rational
coefficients and no external dependencies. Monomial occupation vectors
have squared norm equal to the product of their occupation factorials.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement, permutations
from math import comb, factorial, prod


MODES = (-3, -2, -1, 1, 2, 3)
# Each term is listed once, so a distinct daughter pair has already absorbed
# the ordered list's multiplicity into its coupling.
SPLITS = (
    ((1, 2), 3, Fraction(2, 3)),
    ((1, 1), 2, Fraction(-3, 5)),
    ((-2, 3), 1, Fraction(5, 7)),
    ((-1, -1), -2, Fraction(1, 4)),
    ((-3, 2), -1, Fraction(-2, 5)),
)
TRIPLES = (
    ((-3, 1, 2), Fraction(4, 9)),
    ((-2, 1, 1), Fraction(1, 3)),
    ((-1, -1, 2), Fraction(-3, 8)),
    ((-2, -1, 3), Fraction(1, 5)),
)


def occupation_factor(state):
    return prod(factorial(count) for count in Counter(state).values())


def ladder(state, outgoing, incoming):
    occupations = Counter(state)
    coefficient = 1
    for mode in incoming:
        if occupations[mode] == 0:
            return (), 0
        coefficient *= occupations[mode]
        occupations[mode] -= 1
    occupations.update(outgoing)
    return tuple(sorted(occupations.elements())), coefficient


def occupation_action(state, terms):
    result = defaultdict(Fraction)
    for outgoing, incoming, coupling in terms:
        target, coefficient = ladder(state, outgoing, incoming)
        result[target] += coupling * coefficient
    return {state: value for state, value in result.items() if value}


def tensor_kernels():
    # sqrt(2) B for the one-to-two column and sqrt(6) C for the three-particle
    # vacuum column, in the ordinary ordered tensor basis.
    split = defaultdict(Fraction)
    triple = defaultdict(Fraction)
    for daughters, parent, coupling in SPLITS:
        assert sum(daughters) == parent
        for ordered in set(permutations(daughters)):
            split[ordered, (parent,)] += occupation_factor(daughters) * coupling
    for daughters, coupling in TRIPLES:
        assert sum(daughters) == 0
        for ordered in set(permutations(daughters)):
            triple[ordered, ()] += occupation_factor(daughters) * coupling
    return split, triple


def adjoint(kernel):
    return {(incoming, outgoing): coefficient for (outgoing, incoming), coefficient in kernel.items()}


def symmetrized_action(state, kernel, incoming_count, outgoing_count, scale):
    """Compute the symmetric-tensor lift in J_n = sqrt(n!) U_n coordinates."""
    size = len(state)
    if size < incoming_count:
        return {}
    columns = defaultdict(list)
    for (outgoing, incoming), coefficient in kernel.items():
        columns[incoming].append((outgoing, coefficient))
    output_size = size - incoming_count + outgoing_count
    input_weight = occupation_factor(state)
    orbit_sums = defaultdict(Fraction)
    for ordered_input in set(permutations(state)):
        prefix, tail = ordered_input[:incoming_count], ordered_input[incoming_count:]
        for outgoing, coefficient in columns[prefix]:
            orbit_sums[tuple(sorted(outgoing + tail))] += coefficient * input_weight
    # The projection averages over each output orbit. Dividing by its size
    # and by the new occupation factorial is equivalent to dividing by m!.
    return {
        orbit: scale * value / factorial(output_size)
        for orbit, value in orbit_sums.items()
        if value
    }


def inner(left, right):
    return sum(
        left[state] * coefficient * occupation_factor(state)
        for state, coefficient in right.items()
        if state in left
    )


def apply_vector(vector, terms):
    result = defaultdict(Fraction)
    for state, weight in vector.items():
        for target, element in occupation_action(state, terms).items():
            result[target] += weight * element
    return {state: value for state, value in result.items() if value}


def check_actions():
    split, triple = tensor_kernels()
    raise_terms = [(daughters, (parent,), coupling) for daughters, parent, coupling in SPLITS]
    lower_terms = [(incoming, outgoing, weight) for outgoing, incoming, weight in raise_terms]
    create_terms = [(daughters, (), coupling) for daughters, coupling in TRIPLES]
    destroy_terms = [(incoming, outgoing, weight) for outgoing, incoming, weight in create_terms]
    # Use actual one-to-two columns to set the squared one-body weights.
    one_body = {
        mode: inner(image, image)
        for mode in MODES
        for image in [occupation_action((mode,), raise_terms)]
    }
    # These columns occupy different total momenta, so B*B is diagonal.
    for mode in MODES:
        for other_mode in MODES:
            if mode != other_mode:
                assert inner(
                    occupation_action((mode,), raise_terms),
                    occupation_action((other_mode,), raise_terms),
                ) == 0
    vacuum_creation = occupation_action((), create_terms)
    triple_norm_squared = inner(vacuum_creation, vacuum_creation)

    states_checked = 0
    for size in range(5):
        states = list(combinations_with_replacement(MODES, size))
        for state in states:
            channels = (
                (raise_terms, split, 1, 2, comb(size + 1, 2)),
                (lower_terms, adjoint(split), 2, 1, Fraction(size - 1, 2)),
                (create_terms, triple, 0, 3, comb(size + 3, 3)),
                (destroy_terms, adjoint(triple), 3, 0, Fraction(1, 6)),
            )
            for terms, kernel, incoming_count, outgoing_count, scale in channels:
                actual = occupation_action(state, terms)
                lifted = symmetrized_action(state, kernel, incoming_count, outgoing_count, scale)
                assert actual == lifted
                assert all(sum(target) == sum(state) for target in actual)
            raised = occupation_action(state, raise_terms)
            created = occupation_action(state, create_terms)
            assert inner(raised, raised) <= (
                Fraction(size * (size + 1), 2) * sum(one_body[m] for m in state) * occupation_factor(state)
            )
            assert inner(created, created) <= (
                comb(size + 3, 3) * triple_norm_squared * occupation_factor(state)
            )
            states_checked += 1

        vector = {state: Fraction((-1)**i, i + 2) for i, state in enumerate(states[::4])}
        raised = apply_vector(vector, raise_terms)
        free_weight = sum(
            coefficient**2 * sum(one_body[m] for m in state) * occupation_factor(state)
            for state, coefficient in vector.items()
        )
        assert inner(raised, raised) <= Fraction(size * (size + 1), 2) * free_weight
        for raising, lowering in ((raise_terms, lower_terms), (create_terms, destroy_terms)):
            image = apply_vector(vector, raising)
            probe = {state: Fraction(i + 1, 2 * i + 3) for i, state in enumerate(sorted(image))}
            assert inner(image, probe) == inner(vector, apply_vector(probe, lowering))

    # Compression removes every coupling involving a momentum above the cutoff.
    cutoff = 2
    core = [state for size in (0, 1, 2, 3) for state in combinations_with_replacement(MODES, size)
            if all(abs(mode) <= cutoff for mode in state)]
    all_terms = raise_terms + lower_terms + create_terms + destroy_terms
    restricted = [term for term in all_terms if all(abs(mode) <= cutoff for mode in term[0] + term[1])]
    for state in core:
        compressed = {
            target: value
            for target, value in occupation_action(state, all_terms).items()
            if all(abs(mode) <= cutoff for mode in target)
        }
        assert compressed == occupation_action(state, restricted)
    assert occupation_action((1,), all_terms)[(-2, 3)] == Fraction(5, 7)
    assert (-2, 3) not in occupation_action((1,), restricted)
    print(f"{states_checked} exact occupation states agree in all four channels.")
    print("Adjoints, the one-body bound, the triple bound, and finite-mode compression agree.")


def check_large_occupation():
    daughters, parent, coupling = SPLITS[0]
    assert len(set(daughters + (parent,))) == 3
    raise_terms = [(pair, (source,), weight) for pair, source, weight in SPLITS]
    for population in (1, 4, 16, 64, 256):
        state = tuple(sorted(daughters * population + (parent,) * population))
        target, amplitude = ladder(state, daughters, (parent,))
        assert occupation_action(state, raise_terms)[target] == amplitude * coupling
        coefficient_squared = coupling**2 * amplitude**2 * Fraction(
            occupation_factor(target), occupation_factor(state)
        )
        assert coefficient_squared == coupling**2 * population * (population + 1)**2
        total = len(state)
        assert sum(map(abs, state)) == 2 * total
        ratio = coefficient_squared / total**3
        limit = coupling**2 / 27
        assert ratio == limit * (1 + Fraction(1, population))**2
        print(f"Total occupation {total:3d}, squared witness / N^3 = {float(ratio):.9f}.")
    print(f"Exact limiting squared coefficient {limit}.")


if __name__ == "__main__":
    check_actions()
    check_large_occupation()
