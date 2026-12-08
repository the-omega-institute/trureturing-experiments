"""Exact joint Gaussian checks for the full marked quadratic bounds."""

from fractions import Fraction as F
from itertools import product
from typing import NamedTuple


class Field(NamedTuple):
    vector: tuple
    phase: int  # Multiply the real vector by i when the phase is one.


def dot(first, second):
    return sum(x * y for x, y in zip(first, second))


def joint_covariance(trace_widths, complement_widths):
    count = len(trace_widths)
    trace = []
    complement = []
    for index, (width, other_width) in enumerate(zip(trace_widths, complement_widths)):
        trace_axis = [F(row == index) for row in range(count)]
        other_axis = [F(row == index + count) for row in range(2 * count)]
        # Shear Q by the complementary coordinate and shift the complementary
        # momentum oppositely. The final real coordinate is common Gaussian noise.
        trace_q = [width * entry for entry in trace_axis]
        trace_q += [width * entry / 3 for entry in trace_axis]
        trace_p = [entry / (2 * width) for entry in trace_axis] + [F(0)] * count
        other_q = [other_width * entry for entry in other_axis]
        other_p = [entry / (2 * other_width) for entry in other_axis]
        other_p[:count] = [-entry / (6 * other_width) for entry in trace_axis]
        trace.append((Field((*trace_q, width / 7), 0), Field((*trace_p, F(0)), 1)))
        complement.append((
            Field((*other_q, other_width / 5), 0), Field((*other_p, F(0)), 1),
        ))
    return trace, complement


def symmetric_tensor(terms):
    size = len(terms[0][1].vector)
    real = [[F(0) for _ in range(size)] for _ in range(size)]
    imaginary = [[F(0) for _ in range(size)] for _ in range(size)]
    for coefficient, first, second in terms:
        phase = first.phase + second.phase
        target = imaginary if phase == 1 else real
        signed_half = coefficient / 2 if phase < 2 else -coefficient / 2
        for i, j in product(range(size), repeat=2):
            target[i][j] += signed_half * (
                first.vector[i] * second.vector[j] + second.vector[i] * first.vector[j]
            )
    return real, imaginary


def tensor_inner(first, second):
    return sum(dot(row, other) for part, other_part in zip(first, second)
               for row, other in zip(part, other_part))


def wick_variance(terms):
    variance = F(0)
    for (weight, x, y), (other, u, v) in product(terms, repeat=2):
        phase = (u.phase + v.phase - x.phase - y.phase) % 4
        contractions = dot(x.vector, u.vector) * dot(y.vector, v.vector)
        contractions += dot(x.vector, v.vector) * dot(y.vector, u.vector)
        variance += weight * other * (1, 0, -1, 0)[phase] * contractions
    return variance


def check_full_row():
    # Two real oscillators at each squared momentum 24, 48, and 80.
    mode_weights = (5, 5, 7, 7, 9, 9)
    trace_widths = tuple(F(i + 2, 20 * weight**4) for i, weight in enumerate(mode_weights))
    complement_widths = tuple(F(1, weight) for weight in mode_weights)
    trace, complement = joint_covariance(trace_widths, complement_widths)
    pairs = trace + complement
    for i, (q, _) in enumerate(pairs):
        for j, (_, p) in enumerate(pairs):
            assert dot(q.vector, p.vector) == F(i == j, 2)
    # Real within-type columns ensure the remaining CCR are zero.
    assert all(q.phase == 0 and p.phase == 1 for q, p in pairs)
    assert dot(trace[0][0].vector, complement[1][0].vector) > 0
    assert dot(trace[0][1].vector, complement[0][1].vector) < 0

    momentum_terms, mixed_terms, position_terms = [], [], []
    momentum_trace, weighted_mixed, trace_moment, complement_moment = (F(0),) * 4
    for weight, (q, p), (z, v) in zip(mode_weights, trace, complement):
        # On the unit initial radiation slice a(k) = (|k|^2 - 12)/24.
        a = F(weight**2 - 13, 24)
        assert a >= F(weight**2, 50)
        q_variance, p_variance = dot(q.vector, q.vector), dot(p.vector, p.vector)
        z_variance, v_variance = dot(z.vector, z.vector), dot(v.vector, v.vector)
        assert z_variance + v_variance < weight**5
        trace_moment += weight**6 * q_variance
        complement_moment += weight**6 * (z_variance + v_variance)
        momentum_trace += a * p_variance
        momentum_terms.append((a, p, p))
        mixed_terms.extend([
            (F(weight**4, 3), q, p),
            (F(weight**4, 4), z, p),
            (F(weight**4, 6), v, p),
        ])
        combined = tuple(x / 3 + y / 4 for x, y in zip(q.vector, z.vector))
        weighted_mixed += weight**8 / a * (dot(combined, combined) + v_variance / 36)
        position_terms.extend([
            (F(weight**6, 5), q, z),
            (F(weight**6, 4), z, z),
            (F(weight**6, 6), v, v),
            (-F(weight**6, 7), z, v),
        ])

    expected_complement = sum(
        weight**6 * (F(26, 25 * weight**2) + F(5 * weight**2, 18))
        for weight in mode_weights
    )
    assert complement_moment == expected_complement > 0
    total_moment = trace_moment + complement_moment
    assert weighted_mixed <= 50 * total_moment

    momentum = symmetric_tensor(momentum_terms)
    mixed = symmetric_tensor(mixed_terms)
    position = symmetric_tensor(position_terms)
    momentum_squared = tensor_inner(momentum, momentum)
    mixed_squared = tensor_inner(mixed, mixed)
    position_squared = tensor_inner(position, position)
    assert momentum_squared >= momentum_trace**2 / len(mode_weights)
    assert 0 < mixed_squared <= weighted_mixed * momentum_trace
    assert 0 < position_squared <= total_moment**2
    assert tensor_inner(momentum, mixed) < 0
    assert 36 * mixed_squared < momentum_squared
    assert 1024 * position_squared < momentum_squared

    terms = momentum_terms + mixed_terms + position_terms
    total = symmetric_tensor(terms)
    variance = wick_variance(terms)
    assert variance == 2 * tensor_inner(total, total)
    triangle_factor = (1 - F(1, 6) - F(1, 32))**2
    assert 2 * triangle_factor * momentum_squared <= variance < 2 * momentum_squared
    print(f"joint complementary moment M_Z={complement_moment}")
    print(f"mixed and no-P squared norm ratios {float(mixed_squared / momentum_squared):.6g}, "
          f"{float(position_squared / momentum_squared):.6g}")
    print(f"full centered variance / momentum-only variance "
          f"{float(variance / (2 * momentum_squared)):.9g}")


def check_sparse_moment():
    # One sparse canonical pair on each dyadic shell. Its complementary
    # width r^8 and reciprocal momentum width have uncertainty product 1/2.
    cumulative = F(0)
    for exponent in range(1, 6):
        radius = 2**exponent
        width = radius**8
        complement_variance = width**2 + F(1, 4 * width**2)
        assert complement_variance > radius**5
        cumulative += (1 + radius**2)**3 * complement_variance
        # A trace width r^-9 on the same shell gives this exact squared delta.
        delta_squared = F((1 + radius**2)**3, radius**18)
        assert 0 < delta_squared * cumulative / radius**14 <= F(16, radius**4)
    print("sparse variances exceed the pointwise exponent and satisfy the cumulative bound")


if __name__ == "__main__":
    check_full_row()
    check_sparse_moment()
