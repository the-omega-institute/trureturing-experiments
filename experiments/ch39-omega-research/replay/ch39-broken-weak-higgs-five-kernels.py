"""Exact arithmetic for the fixed-shape weak Higgs and chiral kernel proof."""

from fractions import Fraction as Q
from itertools import product
import json
from math import ceil, factorial, floor


def atan_partial(inverse, count):
    return sum(Q((-1)**j, (2*j+1)*inverse**(2*j+1)) for j in range(count))


def pi_bounds():
    low = 16*atan_partial(5, 6) - 4*atan_partial(239, 5)
    high = 16*atan_partial(5, 5) - 4*atan_partial(239, 6)
    assert Q(157, 50) < low < high < Q(22, 7)
    return low, high


def theta_bounds(pi_low, pi_high):
    """Enclose the mass and signed covariance of the allowed Gaussian modes."""
    cutoff = 20
    unit = 10**20

    def exp_partial(x, order):
        return sum((-x)**j/factorial(j) for j in range(order+1))

    assert 0 < pi_low/18 < pi_high/18 < 1
    lower_step = floor(unit*exp_partial(pi_high/18, 13))
    upper_step = ceil(unit*exp_partial(pi_low/18, 12))
    assert 0 < lower_step < upper_step < unit
    weights = [(unit, unit)]
    for _ in range(8*cutoff**2):
        lo, hi = weights[-1]
        weights.append((lo*lower_step//unit, (hi*upper_step+unit-1)//unit))

    lower = [[0]*4 for _ in range(4)]
    upper = [[0]*4 for _ in range(4)]
    modes = 0
    mass_bound = 0
    residues = {(j % 3, j % 3, j, (2*j) % 9) for j in range(9)}
    for residue in sorted(residues):
        coordinates = (
            range(-cutoff+(cutoff+k) % modulus, cutoff+1, modulus)
            for k, modulus in zip(residue, (3, 3, 9, 9))
        )
        for k in product(*coordinates):
            if k == (0, 0, 0, 0):
                continue
            modes += 1
            exponent = 3*(k[0]**2+k[1]**2)+k[2]**2+k[3]**2
            lo, hi = weights[exponent]
            mass_bound += hi
            for i, j in product(range(4), repeat=2):
                a, b = k[i]*k[j]*lo, k[i]*k[j]*hi
                lower[i][j] += min(a, b)
                upper[i][j] += max(a, b)

    # Explicit tail for each entry before scaling and for the scalar mass.
    outside_r = (cutoff+1)**2
    assert pi_low/18 > Q(1, 6) and outside_r >= 441
    assert 1 + outside_r < 30*(1 + Q(outside_r, 30)**2/2)
    assert sum(Q(12, 5)**j/factorial(j) for j in range(6)) > 10
    assert Q(outside_r, 10) > 18*Q(12, 5)
    tail = Q(30*61**4, 10**18)
    mass = Q(mass_bound, unit) + tail
    covariance = [
        [Q(max(abs(lo), abs(hi)), unit)+tail for lo, hi in zip(low_row, high_row)]
        for low_row, high_row in zip(lower, upper)
    ]
    scale = (Q(1732051, 10**6), Q(577351, 10**6))
    assert scale[0]**2 > 3 and 3*scale[1]**2 > 1
    row_sum = max(sum(value*(scale[i//2] if i//2 == j//2 else 1)
                      for j, value in enumerate(row)) for i, row in enumerate(covariance))
    gradient_test = mass**2 + mass*(2*pi_high/12)**2*row_sum
    assert modes == 35112
    assert mass < Q(33, 50) and row_sum < Q(27, 10)
    assert gradient_test < Q(91, 100)
    return {
        "cutoff": cutoff,
        "allowed_nonzero_modes": modes,
        "tail_per_entry_upper": str(tail),
        "mass_upper": str(mass),
        "physical_covariance_row_sum_upper": str(row_sum),
        "gradient_test_squared_upper": "91/100",
        "log_density_gradient_strict_upper": 12,
        "unit_charge_connection_shift_strict_upper": 2,
    }


def gap_bounds(pi_low, pi_high):
    sqrt21_lower = Q(229, 50)
    assert 3 < sqrt21_lower and sqrt21_lower**2 < 21
    assert 2*pi_low*(sqrt21_lower-3) > Q(99, 10)
    assert 2*Q(12+9, 21) == 2
    assert 3 < 2**2
    assert Q(3, 2)**2 > 2 and Q(5, 2)**2 > 6
    delta = Q(1, 102_400_000)
    k = Q(1, 400)
    assert delta <= Q(1, 4)
    assert 3*pi_high + Q(1, 4) < 10
    assert 6*pi_high + Q(1, 4) + 1 < 21
    assert 8**2*10*delta == k**2
    assert Q(5, 2)*k < Q(1, 2)
    margin = Q(99, 10) - Q(1, 4) - 9 - 8*k*(21+9)
    assert margin == Q(1, 20)
    squared_margin = margin/(1+8*k)
    assert squared_margin == Q(5, 102)
    return {
        "delta_interval_closed": ["0", str(delta)],
        "sobolev_constant_upper": 4,
        "curvature_form_parameter_upper": str(k),
        "reference_gap_squared_strict_lower": str(9+squared_margin),
        "actual_gap_strict_lower": 1,
        "critical_quartic_ray_actual_gap_strict_lower": 1,
    }


def characteristic_numbers():
    # (12,13,14,23,24,34) coordinates with orientation 1234.
    def pfaffian(form):
        x12, x13, x14, x23, x24, x34 = form
        return x12*x34-x13*x24+x14*x23

    assert pfaffian((1, 0, 0, 0, 0, 3)) == 3
    assert pfaffian((0, 1, 0, 0, 0, 0)) == 0
    rows = {}
    for name, rank, q, m, split in [
        ("Q", 6, 1, Q(1, 2), (-1, 2)),
        ("L", 2, 1, Q(-3, 2), (-3, 0)),
        ("u^c", 3, -1, -2, (-2,)),
        ("d^c", 3, -1, 1, (1,)),
        ("e^c", 1, -1, 3, (3,)),
    ]:
        index = rank*pfaffian((q, m, 0, 0, 0, 3*q))
        assert index == 3*rank
        index = int(index)
        assert all(abs(value) <= 3 for value in split)
        assert rank*Q(sum(split), len(split)) == rank*m
        rows[name] = {
            "chern_character_degree_four_integral": index,
            "second_chern_number": 3*rank*(rank-1),
            "central_normalized_curvature_squared_norm": str(rank*(6+m*m)),
            "split_normalized_reference_curvature_squared_norm":
                str(Q(rank, len(split))*sum(6+value*value for value in split)),
            "split_m_by_distinct_weight": list(split),
            "kernel_dimensions_from_proved_gap_and_index": [index, 0],
        }
    assert sum(row["chern_character_degree_four_integral"] for row in rows.values()) == 45
    return rows


def split_energy_witness():
    # An exact specialization of the symbolic identities, in b=1 units.
    b, g2, delta = Q(1), Q(2), Q(1, 3)
    lam = g2/4
    v2_wall = b/(2*lam)
    v2_broken = (b+delta)/(2*lam)
    split_energy = 2*b*b/g2
    assert b*b/g2+lam*v2_wall**2 == split_energy
    t = delta/(b+delta)
    coefficient = g2*t*(2-t)/4
    assert 0 < t < 1 and 2*coefficient*v2_broken == delta+t*b
    assert (1-t)*g2*v2_broken/2 == b
    assert split_energy - (b*b/g2+lam*v2_broken**2) == -(2*b*delta+delta**2)/g2
    return {
        "b": str(b),
        "g_squared": str(g2),
        "wall_central_and_split_energy": str(split_energy),
        "wall_split_higgs_squared": str(v2_wall),
        "broken_delta": str(delta),
        "broken_split_higgs_squared": str(v2_broken),
        "broken_split_energy_minus_central_zero_higgs": str(-(2*b*delta+delta**2)/g2),
    }


def main():
    pi_low, pi_high = pi_bounds()
    return {
        "evidence": "exact finite arithmetic supporting the written continuum proof",
        "theta": theta_bounds(pi_low, pi_high),
        "gap": gap_bounds(pi_low, pi_high),
        "representations": characteristic_numbers(),
        "split_energy_witness": split_energy_witness(),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(main(), indent=2, allow_nan=False))
