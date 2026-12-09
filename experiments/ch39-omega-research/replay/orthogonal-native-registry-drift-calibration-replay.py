"""Exact checks for calibration boundaries and paired sine bias coefficients."""

from fractions import Fraction as Q
from itertools import combinations
from math import prod
from pathlib import Path
from runpy import run_path


harmonics = run_path(str(Path(__file__).with_name("orthogonal-native-registry-prime-harmonics-replay.py")))
character = harmonics["character"]
weights = tuple(2**bit for bit in range(6))


def angles(gains):
    return tuple(sum(gain * (2 * (address >> bit & 1) - 1)
                     for bit, gain in enumerate(gains))
                 for address in range(64))


def check_calibration():
    resonance = Q(1, 65)
    collision = Q(1, 63)
    threshold = Q(1, 3)
    assert (1 + resonance) / (1 - resonance) == Q(33, 32)
    assert 16 * (1 + resonance) / (1 - resonance) == Q(33, 2)
    assert 16 * (1 - resonance) / (1 + resonance) > Q(31, 2)
    assert Q(1, 4) * (1 + resonance) / (1 - resonance) < Q(1, 3)
    assert (1 + threshold) == 2 * (1 - threshold) == Q(4, 3)

    for error in (Q(1, 256), resonance, collision):
        gains = tuple(weight * (1 - error if bit == 5 else 1 + error)
                      for bit, weight in enumerate(weights))
        ordered = angles(gains)
        assert min(b - a for a, b in zip(ordered, ordered[1:])) == 2 * (1 - 63 * error)
        assert ordered[32] - ordered[31] == 2 * (1 - 63 * error)
        assert len(set(gains)) == 6

    pi_upper = Q(22, 7)
    change = pi_upper / 255
    lower_response = (2 / pi_upper - change) * (
        1 - change**2 * sum(4**distance for distance in range(1, 6)) / 2
    )
    assert lower_response > Q(1, 2)
    print("PASS. Exact thresholds 1/65, 1/63, and 1/3, with a certified response margin at 1/256.")


def vandermonde_coefficient(nodes):
    from itertools import permutations

    columns = len(nodes)
    total = 0
    for order in permutations(range(columns)):
        inversions = sum(a > b for a, b in combinations(order, 2))
        total += (-1)**inversions * prod(nodes[k]**(2 * index + 1)
                                       for index, k in enumerate(order))
    assert total == prod(nodes) * prod(b*b - a*a for a, b in combinations(nodes, 2))
    return total


def check_joint_series():
    coefficients = [Q(1)]
    for index in range(1, 6):
        coefficients.append(sum(coefficients[a] * coefficients[index - 1 - a]
                                for a in range(index)) / (2 * index + 1))
    assert coefficients == [1, Q(1, 3), Q(2, 15), Q(17, 315), Q(62, 2835), Q(1382, 155925)]
    collision = Q(1, 63)
    colliding_code = tuple(weight * (1 - collision if bit == 5 else 1 + collision)
                           for bit, weight in enumerate(weights))
    assert angles(colliding_code)[31] == angles(colliding_code)[32]
    assert vandermonde_coefficient(tuple(range(1, 7))) > 0
    assert vandermonde_coefficient(colliding_code) > 0
    assert vandermonde_coefficient((Q(4, 3), Q(4, 3), 4, 8, 16, 32)) == 0
    assert sum(2 * index + 1 for index in range(6)) == 36
    frequencies = tuple(Q(index, 256) for index in range(1, 7))
    assert frequencies[-1] * Q(4, 3) * weights[-1] == 1
    assert all(Q(2, 3) * high - Q(4, 3) * low >= Q(4, 3)
               for low, high in zip(weights, weights[2:]))
    print("PASS. The determinant leads at order 36, survives the angle collision, and vanishes at equal gains.")


def check_paired_scores():
    def cosine(exponent):
        return character([(exponent, Q(1, 2)), (-exponent, Q(1, 2))])

    for bit in range(6):
        factor = 2**(5 - bit)
        for address in range(64):
            exponent = factor * (2 * address - 63)
            residue = exponent % 128
            if not bit:
                assert residue in (32, 96)
                assert cosine(exponent) == (0,) * 64
                continue
            # The nearest sine extremum is at a phase residue of ±32.
            assert min(abs(residue - 32), abs(residue - 96)) >= factor
            shifted = (address + 2**(bit - 1)) % 64
            shifted_exponent = factor * (2 * shifted - 63)
            shifted_sine = character([(32 + shifted_exponent, Q(-1, 2)),
                                      (32 - shifted_exponent, Q(1, 2))])
            assert shifted_sine == cosine(exponent)
    print("PASS. The highest sine has exactly zero derivative. The other five have the exact cosine/sine bias-factor pairing.")


def check_full_record_collision():
    fair = [Q(1, 64)] * 64
    biased = [Q(1, 64) * (1 - Q(1, 1024) * sum(
        (bit + 1) * (1 - 2 * (address >> bit & 1)) for bit in range(6)
    )) for address in range(64)]
    assert sum(fair) == sum(biased) == 1 and fair != biased
    residual_fair, residual_biased = fair.copy(), biased.copy()
    cumulative = 0
    midpoint_mass = []
    for address in range(63):
        cumulative += fair[address] - biased[address]
        if cumulative > 0:
            residual_fair[address] -= cumulative
            residual_biased[address + 1] -= cumulative
        else:
            residual_fair[address + 1] += cumulative
            residual_biased[address] += cumulative
        midpoint_mass.append(abs(cumulative))
    assert residual_fair == residual_biased
    assert min(residual_fair) >= 0 and sum(residual_fair) + sum(midpoint_mass) == 1
    assert any(midpoint_mass)
    print("PASS. Two distinct six-bit laws have identical paired midpoint records at the sharp error threshold.")


if __name__ == "__main__":
    check_calibration()
    check_joint_series()
    check_paired_scores()
    check_full_record_collision()
