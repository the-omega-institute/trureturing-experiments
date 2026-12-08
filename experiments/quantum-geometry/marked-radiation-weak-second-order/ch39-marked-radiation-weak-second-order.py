"""Exact Wick and occupation replay for the weak second Dyson coefficient.

Run with Python 3. A finite signed momentum lattice, Gaussian rational
couplings and two constant time segments supply the fixtures.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import comb, factorial, prod


@dataclass(frozen=True)
class Number:
    real: Q = Q(0)
    imaginary: Q = Q(0)

    def __add__(self, other):
        return Number(self.real + other.real, self.imaginary + other.imaginary)

    def __mul__(self, other):
        if isinstance(other, Number):
            return Number(
                self.real * other.real - self.imaginary * other.imaginary,
                self.real * other.imaginary + self.imaginary * other.real,
            )
        return Number(self.real * other, self.imaginary * other)

    __rmul__ = __mul__

    def conjugate(self):
        return Number(self.real, -self.imaginary)

    def __bool__(self):
        return bool(self.real or self.imaginary)


ZERO, I = Number(), Number(Q(0), Q(1))


def add(*terms):
    result = defaultdict(Number)
    for polynomial, scale in terms:
        for monomial, coefficient in polynomial.items():
            result[monomial] += coefficient * scale
    return {monomial: coefficient for monomial, coefficient in result.items() if coefficient}


def adjoint(polynomial):
    return {
        (annihilators, creators): coefficient.conjugate()
        for (creators, annihilators), coefficient in polynomial.items()
    }


def cubics(cutoff):
    modes = tuple(mode for mode in range(-cutoff, cutoff + 1) if mode)
    p, q = {}, {}
    for first, second in combinations_with_replacement(modes, 2):
        parent = first + second
        if parent in modes:
            term = ((first, second), (parent,))
            p[term] = Number(Q(1, 1 + abs(first) + abs(second)))
            q[term] = Number(Q(first - second, 7), Q(1 + parent**2, 13))
        if parent and -parent in modes and second <= -parent:
            term = ((first, second, -parent), ())
            p[term] = Number(Q(1, 1 + abs(first) + abs(second) + abs(parent)))
            q[term] = Number(Q(first, 5), Q(1 + abs(second), 11))
    p = add((p, 1), (adjoint(p), 1))
    q = add((q, 1), (adjoint(q), 1))
    assert p == adjoint(p) and q == adjoint(q)
    assert all(sum(creators) == sum(annihilators) for creators, annihilators in p.keys() | q.keys())
    return p, q


def normal_product(left, right):
    coefficients = defaultdict(Number)
    for (left_creators, left_annihilators), first in left.items():
        left_counts = Counter(left_annihilators)
        for (right_creators, right_annihilators), second in right.items():
            right_counts = Counter(right_creators)
            overlap = left_counts & right_counts
            sizes = tuple(range(count + 1) for count in overlap.values())
            for contractions in product(*sizes):
                paired = Counter(dict(zip(overlap, contractions)))
                multiplicity = prod(
                    comb(left_counts[mode], count) * comb(right_counts[mode], count) * factorial(count)
                    for mode, count in paired.items()
                )
                creators = tuple(sorted(left_creators + tuple((right_counts - paired).elements())))
                annihilators = tuple(sorted(right_annihilators + tuple((left_counts - paired).elements())))
                coefficients[creators, annihilators] += first * second * multiplicity
    return {term: coefficient for term, coefficient in coefficients.items() if coefficient}


def action(polynomial, source):
    result = defaultdict(Number)
    for (creators, annihilators), coefficient in polynomial.items():
        for state, weight in source.items():
            occupation = Counter(state)
            amplitude = 1
            for mode in annihilators:
                amplitude *= occupation[mode]
                if amplitude == 0:
                    break
                occupation[mode] -= 1
            if amplitude:
                occupation.update(creators)
                target = tuple(sorted(occupation.elements()))
                result[target] += coefficient * weight * amplitude
    return {state: weight for state, weight in result.items() if weight}


def degree_part(operator, degree, external_cutoff):
    return {
        (creators, annihilators): coefficient
        for (creators, annihilators), coefficient in operator.items()
        if len(creators) + len(annihilators) == degree
        and all(abs(mode) <= external_cutoff for mode in creators + annihilators)
    }


def occupation_norm_factor(state):
    return prod(factorial(count) for count in Counter(state).values())


def matrix_element(left, image):
    return image.get(left, ZERO) * occupation_norm_factor(left)


def check_exact_dyson():
    external_modes = (-2, -1, 1, 2)
    external = [
        state for count in range(4)
        for state in combinations_with_replacement(external_modes, count)
    ]
    histories = {}
    residuals = {}
    pair = (-1, 1)
    source_states = ((), (1,), (-2, 1, 1), pair, (2, 2, 2), (-2, -1, 1, 2))

    for cutoff in (2, 3, 4, 6, 8):
        p, q = cubics(cutoff)
        pq, qp = normal_product(p, q), normal_product(q, p)
        commutator = add((qp, 1), (pq, -1))
        assert {len(creators) + len(annihilators) for creators, annihilators in commutator} == {0, 2, 4}
        assert adjoint(commutator) == add((commutator, -1))
        quartic = degree_part(commutator, 4, 2)
        lower = add(
            (degree_part(commutator, 0, cutoff), 1),
            (degree_part(commutator, 2, cutoff), 1),
        )
        histories[cutoff] = (
            quartic, lower[(), ()], lower[((1,), (1,))], lower[(pair, ())],
        )

        total = add((p, 1), (q, 1))
        subtraction = add((lower, Q(-1, 2)))
        counterterm_generator = add((subtraction, -1 * I))
        assert adjoint(counterterm_generator) == counterterm_generator
        assert add((subtraction, 1), (counterterm_generator, -1 * I)) == {}

        for source in source_states:
            initial = {source: Number(Q(1))}
            p_first, q_first = action(p, initial), action(q, initial)
            pp = action(p, p_first)
            qq = action(q, q_first)
            qp_direct, pq_direct = action(q, p_first), action(p, q_first)
            direct_commutator = add((qp_direct, 1), (pq_direct, -1))
            assert direct_commutator == action(commutator, initial)
            # Segment P comes first. Intermediate particles are kept at all
            # occupations reached by the cubic, including the +3 channel.
            direct_dyson = add((pp, Q(-1, 2)), (qq, Q(-1, 2)), (qp_direct, -1))
            symmetric = add((action(total, action(total, initial)), Q(-1, 2)))
            antihermitian = add((direct_commutator, Q(-1, 2)))
            assert direct_dyson == add((symmetric, 1), (antihermitian, 1))
            assert direct_dyson == add(
                (symmetric, 1), (action(commutator, initial), Q(-1, 2))
            )

            subtracted = add((direct_dyson, 1), (action(counterterm_generator, initial), -1 * I))
            residual = add((subtracted, 1), (symmetric, -1))
            local = action(quartic, initial)
            for target in [*external, source]:
                result = matrix_element(target, residual)
                expected = matrix_element(target, local) * Q(-1, 2)
                assert result == expected
                residuals[cutoff, target, source] = result

        print(f"R={cutoff}, quartic external monomials={len(quartic)}, "
              f"vacuum commutator={histories[cutoff][1]}.")
    assert histories[2][0] != histories[4][0]
    assert histories[4][0] == histories[6][0] == histories[8][0]
    forced_internal_mode = ((2, 2), (2, 2))
    assert forced_internal_mode not in histories[3][0]
    assert forced_internal_mode in histories[4][0]
    for degree_index in (1, 2, 3):
        assert len({histories[cutoff][degree_index] for cutoff in (4, 6, 8)}) == 3
    for (cutoff, target, source), value in residuals.items():
        if cutoff >= 4:
            assert value == residuals[4, target, source]
    assert any(value for (cutoff, _, _), value in residuals.items() if cutoff == 4)
    print("Normal ordering agrees with direct ladders and the two-segment Dyson identity.")
    print("Scalar, diagonal quadratic and pair quadratic entries vary. The subtracted quartic stabilizes at R=4.")


if __name__ == "__main__":
    check_exact_dyson()
