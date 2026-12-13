"""Replay the fixed one-beat response and exact R477 two-beat Pell score."""

from collections import Counter
from fractions import Fraction
import json
from math import gcd
from pathlib import Path
from runpy import run_path


def multiply(left, right):
    columns = tuple(zip(*right))
    return tuple(
        tuple(sum(a * b for a, b in zip(row, column, strict=True)) for column in columns)
        for row in left
    )


def rotate(matrix, gate):
    return multiply(multiply(gate, matrix), tuple(zip(*gate)))


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def square_pinched(matrix, gate, diagonal_weight, off_diagonal_weight):
    rotated = rotate(matrix, gate)
    pinched = tuple(
        tuple(value * (diagonal_weight if i == j else off_diagonal_weight)
              for j, value in enumerate(row))
        for i, row in enumerate(rotated)
    )
    return multiply(pinched, pinched)


def score(payload, bell):
    # Both matrices are symmetric, so the entrywise contraction is tr(payload B).
    numerator = sum(value * sign for row, bell_row in zip(payload, bell, strict=True)
                    for value, sign in zip(row, bell_row, strict=True))
    return Fraction(numerator, trace(payload))


def sheet_swap_gate(doubled_gate):
    return tuple(
        tuple(Fraction(doubled_gate[i % 4][j % 4], 2) if i // 4 != j // 4 else 0
              for j in range(8))
        for i in range(8)
    )


def verify_one_beat_response(initial, gate, bell, coherent, parities):
    # The doubled gate and unnormalized seed scale the pinched state by
    # 4 * trace(initial). Its square and CHSH numerator are quadratic in eta.
    trace_scale = (4 * trace(initial))**2
    zz, _, _, xx = parities
    for eta in (Fraction(0), Fraction(1, 10), Fraction(24, 187), Fraction(1)):
        retention = 1 - eta
        squared = square_pinched(initial, gate, 1, retention)
        square_trace = Fraction(trace(squared), trace_scale)
        denominator = 17 + 33 * retention**2
        numerator = 5 * (3 + 14 * retention + 11 * retention**2)
        actual_score = score(squared, bell)
        assert square_trace == denominator / 50
        assert actual_score * square_trace == numerator / 50
        assert actual_score - coherent == eta * (24 - 187 * eta) / (5 * denominator)

        zz_expectation = score(squared, zz)
        xx_expectation = score(squared, xx)
        assert zz_expectation * square_trace == 15 * (1 + retention**2) / 50
        assert xx_expectation * square_trace == -30 * retention / 50
        calibration_denominator = 33 * zz_expectation - 15
        assert calibration_denominator > 0
        assert eta == 1 + 8 * xx_expectation / calibration_denominator
        assert 64 * xx_expectation**2 == (15 - 17 * zz_expectation) * calibration_denominator


def verify_witness(initial, payloads, gate, gates, recipes):
    # Evaluate the literal 8x8 recurrence with trace normalization at each beat.
    state = tuple(
        tuple(Fraction(initial[i][j], trace(initial)) if i < 4 and j < 4 else 0
              for j in range(8))
        for i in range(8)
    )
    full_gate = sheet_swap_gate(gate)
    primitive_payloads = []
    entry_gcds = []
    square_traces = []
    for active_sheet, payload in zip((1, 0), payloads, strict=True):
        squared = square_pinched(state, full_gate, 1, Fraction(9, 10))
        square_trace = trace(squared)
        state = tuple(tuple(value / square_trace for value in row) for row in squared)
        divisor = gcd(*(value for row in payload for value in row))
        primitive = tuple(tuple(value // divisor for value in row) for row in payload)
        assert all(
            value == (Fraction(primitive[i % 4][j % 4], trace(primitive))
                      if i // 4 == j // 4 == active_sheet else 0)
            for i, row in enumerate(state) for j, value in enumerate(row)
        )
        primitive_payloads.append(primitive)
        entry_gcds.append(divisor)
        square_traces.append(square_trace)

    trace_denominators = tuple(map(trace, primitive_payloads))
    assert entry_gcds == [16, 4]
    assert trace_denominators == (8746, 26680610164)
    assert square_traces == [Fraction(4373, 5000), Fraction(6670152541, 7649251600)]

    # Terminal measurements use the addressed gate and every signed slot.
    probabilities = []
    for u, v, signs in recipes:
        terminal = rotate(state, sheet_swap_gate(gates[u, v]))
        assert trace(terminal) == 1
        probabilities.append(sum(terminal[i][i] for i in range(8) if signs[i % 4] == 1))
    numerators = (10947472021, 11775569581, 11775569581, 2416051441)
    plus_denominator = trace_denominators[1] // 2
    assert probabilities == [Fraction(n, plus_denominator) for n in numerators]
    assert all(p.denominator == plus_denominator for p in probabilities)
    return {
        "primitive_payloads": primitive_payloads,
        "integer_square_entry_gcds": entry_gcds,
        "payload_trace_denominators": trace_denominators,
        "normalized_input_square_traces": square_traces,
        "terminal_parity_order": ("ZZ", "ZX", "XZ", "XX"),
        "terminal_plus_probabilities": probabilities,
    }


def main():
    here = Path(__file__).resolve().parent
    folded = run_path(str(here / "ch39-folded-pell-preparation.py"))
    pauli = run_path(str(here / "ch39-rational-chsh-cutoff.py"))
    gates, recipes = folded["folded_controls"]()
    z, x, kron = pauli["Z"], pauli["X"], pauli["kron"]
    parities = tuple(folded["pullback"](gates[u, v], signs) for u, v, signs in recipes)
    assert parities == (kron(z, z), kron(z, x), kron(x, z), kron(x, x))
    bell = pauli["chsh"](z, x, z, x)

    m, n = next(pauli["pell_parameters"](5))
    assert (m, n) == (2, 1) and m*m - 2*m*n - n*n == -1
    seed = (m, n, n, -m)
    initial = tuple(tuple(a * b for b in seed) for a in seed)
    coherent = score(initial, bell)
    assert coherent == Fraction(14, 5) and coherent**2 == 8 - Fraction(4, 25)

    # A doubled gate and weights 10, 9 give a positive scalar multiple
    # of the true pinched matrix. The scalar cancels in each normalized square.
    after_one = {address: square_pinched(initial, gate, 10, 9)
                 for address, gate in gates.items()}
    one_beat_max = max(abs(score(payload, bell)) for payload in after_one.values())
    two_beat_scores = Counter(
        score(square_pinched(payload, gate, 10, 9), bell)
        for payload in after_one.values() for gate in gates.values()
    )
    two_beat_max = max(map(abs, two_beat_scores))
    assert len(after_one) == 64 and two_beat_scores.total() == 4096
    assert two_beat_scores[two_beat_max] == two_beat_scores[-two_beat_max] == 32
    assert one_beat_max == Fraction(12255, 4373)
    assert two_beat_max == Fraction(604588860, 215166211)
    assert coherent < one_beat_max < two_beat_max and two_beat_max**2 < 8

    u = tuple(Fraction(sign, 2) for sign in (1, -1, -1, 1))
    v = tuple(Fraction(sign, 2) for sign in (1, -1, 1, 1))
    gate = gates[u, v]
    assert gate == ((1, 1, -1, -1), (1, 1, 1, 1),
                    (-1, 1, 1, -1), (-1, 1, -1, 1))
    assert folded["apply_gate"](gate, seed) == seed
    first = after_one[u, v]
    # Divide out the common scalar before auditing the second integer square.
    first_divisor = gcd(*(value for row in first for value in row))
    second_input = tuple(tuple(value // first_divisor for value in row) for row in first)
    second = square_pinched(second_input, gate, 10, 9)
    assert score(first, bell) == one_beat_max
    assert score(second, bell) == two_beat_max

    verify_one_beat_response(initial, gate, bell, coherent, parities)
    audit = verify_witness(initial, (first, second), gate, gates, recipes)
    p_zz, p_zx, p_xz, p_xx = audit["terminal_plus_probabilities"]
    assert 2 * (p_zz + p_zx + p_xz - p_xx) - 2 == two_beat_max
    gain = two_beat_max - coherent
    assert gain == Fraction(10617346, 1075831055)
    print(json.dumps({
        "seed": (m, n),
        "eta": Fraction(1, 10),
        "repeated_address": (u, v),
        "doubled_gate": gate,
        "iid_word_probability": Fraction(1, len(gates)**2),
        **audit,
        "coherent_ceiling": coherent,
        "one_beat_max_abs_score": one_beat_max,
        "two_beat_max_abs_score": two_beat_max,
        "gain_over_coherent_ceiling": gain,
        "one_beat_words_checked": len(after_one),
        "two_beat_words_checked": two_beat_scores.total(),
        "two_beat_positive_max_count": two_beat_scores[two_beat_max],
        "two_beat_negative_max_count": two_beat_scores[-two_beat_max],
    }, default=str, indent=2))


if __name__ == "__main__":
    main()
