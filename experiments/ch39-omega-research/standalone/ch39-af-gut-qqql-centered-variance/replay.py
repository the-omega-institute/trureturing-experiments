"""Exact beta=0 QQQL trace certificate, using only the Python standard library."""

import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import isqrt

FIELDS = tuple(product(range(4), range(2), range(2)))
MODES = {field: index for index, field in enumerate(FIELDS)}
DIMENSION = 1 << len(FIELDS)
COLOR_MASKS = [sum(1 << MODES[c, w, s] for w, s in product(range(2), repeat=2))
               for c in range(4)]
WEAK_PLUS = sum(1 << index for index, (_, w, _) in enumerate(FIELDS) if w == 0)
SPIN_PLUS = sum(1 << index for index, (_, _, s) in enumerate(FIELDS) if s == 0)


def parity(items):
    return (-1) ** sum(left > right for left, right in combinations(items, 2))


def contact_coefficients():
    coefficients = Counter()
    for a, b, c in permutations(range(3)):
        for i, k, p, r in product(range(2), repeat=4):
            modes = (MODES[a, i, p], MODES[b, 1-i, 1-p],
                     MODES[c, k, r], MODES[3, 1-k, 1-r])
            mask = sum(1 << mode for mode in modes)
            coefficients[mask] += parity(modes) * parity((a, b, c)) * (-1) ** (i+k+p+r)
    return {mask: value for mask, value in coefficients.items() if value}


def weighted_traces(coefficients):
    """Return torus weight counts and the corresponding traces of OO*."""
    counts, traces = Counter(), Counter()
    squares = [(mask, value**2) for mask, value in coefficients.items()]
    full_trace = 0
    for state in range(DIMENSION):
        # Distinct monomials produce distinct occupation sets from this state.
        outgoing_norm = sum(square for mask, square in squares if not state & mask)
        full_trace += outgoing_norm
        *colors, leptons = [(state & mask).bit_count() for mask in COLOR_MASKS]
        if sum(colors) != 3 * leptons:
            continue
        weak = 2 * (state & WEAK_PLUS).bit_count() - 4 * leptons
        spin = 2 * (state & SPIN_PLUS).bit_count() - 4 * leptons
        weight = (leptons, tuple(colors), weak, spin)
        counts[weight] += 1
        traces[weight] += outgoing_norm
    return counts, traces, full_trace


def singlet_grades(weights, project_spin):
    """Weyl denominator coefficient for SU(3) and weak SU(2), after Y=0."""
    if not project_spin:
        summed = Counter()
        for (grade, colors, weak, _), value in weights.items():
            summed[grade, colors, weak, 0] += value
        weights = summed
    rho = (2, 1, 0)
    su2_shifts = ((0, 1), (2, -1))
    spin_shifts = su2_shifts if project_spin else ((0, 1),)
    grades = []
    for grade in range(5):
        total = 0
        for order in permutations(range(3)):
            colors = tuple(grade + rho[i] - rho[order[i]] for i in range(3))
            for (weak, weak_sign), (spin, spin_sign) in product(su2_shifts, spin_shifts):
                total += parity(order) * weak_sign * spin_sign * weights[grade, colors, weak, spin]
        grades.append(total)
    return grades


def car_action(vector, coefficients, raising):
    result = Counter()
    for state, amplitude in vector.items():
        for mask, value in coefficients.items():
            overlap = state & mask
            if overlap != (0 if raising else mask):
                continue
            spectators = state & ~mask
            crossings = sum((spectators & ((1 << mode) - 1)).bit_count()
                            for mode in range(len(FIELDS)) if mask & (1 << mode))
            result[state ^ mask] += amplitude * value * (-1) ** crossings
    return {state: value for state, value in result.items() if value}


def vacuum_chain(coefficients):
    chain = [{0: 1}]
    for _ in range(4):
        chain.append(car_action(chain[-1], coefficients, raising=True))
    norms = [sum(value**2 for value in vector.values()) for vector in chain]
    assert all(norms)
    assert car_action(chain[-1], coefficients, raising=True) == {}
    assert car_action(chain[0], coefficients, raising=False) == {}
    transition_squares = []
    for grade in range(1, len(chain)):
        ratio = Fraction(norms[grade], norms[grade-1])
        lowered = car_action(chain[grade], coefficients, raising=False)
        assert lowered == {state: ratio * value for state, value in chain[grade-1].items()}
        transition_squares.append(ratio)
    return transition_squares


def variance_example(transition_squares):
    # The unnormalized basis u_k=(O*)^k|0> has rational operator coordinates.
    # Here H0 is diagonal in baryon grade and does not commute with O.
    energies = [Fraction(0), Fraction(-2, 3), Fraction(4, 7), Fraction(2), Fraction(5, 4)]
    size = len(energies)
    examples = []
    for real, imaginary, offset in [
        (Fraction(0), Fraction(0), Fraction(29, 13)),
        (Fraction(3, 10), Fraction(2, 5), Fraction(-7, 11)),
        (Fraction(-1, 2), Fraction(0), Fraction(10007, 3)),
    ]:
        re = [[Fraction(0) for _ in energies] for _ in energies]
        im = [[Fraction(0) for _ in energies] for _ in energies]
        for i, energy in enumerate(energies):
            re[i][i] = energy + offset
        for i, square in enumerate(transition_squares):
            re[i][i+1], im[i][i+1] = square * real, square * imaginary
            re[i+1][i], im[i+1][i] = real, -imaginary
        mean = sum(re[i][i] for i in range(size)) / size
        for i in range(size):
            re[i][i] -= mean
        trace_square = sum(re[i][j] * re[j][i] - im[i][j] * im[j][i]
                           for i, j in product(range(size), repeat=2))
        examples.append(trace_square / size)
    assert examples[1] - examples[0] == examples[2] - examples[0] == Fraction(768, 5)
    return list(map(str, examples))


def sector_result(counts, traces):
    dimension = sum(counts)
    trace = sum(traces)
    return {"dimension": dimension, "dimensions_by_B": counts,
            "trace_OO_dagger": trace, "trace_OO_dagger_by_B": traces,
            "variance_coefficient": str(Fraction(2 * trace, dimension))}


def main():
    coefficients = contact_coefficients()
    selected = sum(1 << MODES[field] for field in [(0, 0, 0), (1, 1, 1), (2, 0, 0), (3, 1, 1)])
    assert (len(coefficients), coefficients[selected], sum(v*v for v in coefficients.values())) == (36, 4, 288)
    counts, traces, full_trace = weighted_traces(coefficients)
    assert full_trace == (1 << 12) * 288
    transitions = vacuum_chain(coefficients)
    assert transitions == [288, 480, 480, 288]
    gauge = sector_result(singlet_grades(counts, False), singlet_grades(traces, False))
    assert gauge["dimensions_by_B"] == [1, 4, 36, 4, 1]
    assert gauge["trace_OO_dagger_by_B"] == [288, 960, 960, 288, 0]
    gauge_spin = sector_result(singlet_grades(counts, True), singlet_grades(traces, True))
    assert gauge_spin["dimensions_by_B"] == [1, 1, 2, 1, 1]
    assert gauge_spin["trace_OO_dagger_by_B"] == [288, 480, 480, 288, 0]
    vacuum = sector_result([1] * 5, [int(square) for square in transitions] + [0])
    sites = [site for site in product(range(isqrt(867) + 1), repeat=3)
             if sum(x*x for x in site) == 867]
    edges = sum(sum((a-b)**2 for a, b in zip(u, v)) <= 804 for u, v in combinations(sites, 2))
    assert (len(sites), edges) == (19, 135) and (17, 17, 17) in sites
    print(json.dumps({
        "full_fock": {"dimension": DIMENSION, "trace_OO_dagger": full_trace,
                      "variance_coefficient": str(Fraction(2 * full_trace, DIMENSION))},
        "gauge_singlets": gauge,
        "gauge_and_spin_singlets": gauge_spin,
        "vacuum_generated_reducing_subspace": vacuum,
        "variance_example_zero_and_two_equal_moduli": variance_example(transitions),
        "shell": {"sites": len(sites), "short_edges": edges},
    }, indent=2))


if __name__ == "__main__":
    main()
