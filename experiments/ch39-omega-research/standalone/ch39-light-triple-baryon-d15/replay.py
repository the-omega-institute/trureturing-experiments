#!/usr/bin/env python3
"""Count leading B=+3 Lorentz and gauge singlets in the minimal SMEFT."""
import json
from collections import Counter, defaultdict
from itertools import permutations, product
from math import comb


def shift_sum(left, right):
    return tuple(a + b for a, b in zip(left, right))


def quark_modes(families, weak_doublet):
    """Track three color occupancies, twice weak weight, twice spin weight."""
    colors = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    weak = (-1, 1) if weak_doublet else (0,)
    return Counter(
        color + (weak_weight, spin_weight)
        for color, weak_weight, spin_weight, _ in product(
            colors, weak, (-1, 1), range(families)
        )
    )


def exterior_by_product(modes, limit):
    levels = [Counter() for _ in range(limit + 1)]
    levels[0][(0, 0, 0, 0, 0)] = 1
    for weight, multiplicity in modes.items():
        for degree in range(limit, -1, -1):
            for taken in range(1, min(multiplicity, degree) + 1):
                offset = tuple(taken * x for x in weight)
                for old_weight, count in levels[degree - taken].items():
                    levels[degree][shift_sum(old_weight, offset)] += (
                        comb(multiplicity, taken) * count
                    )
    return levels


def exterior_by_newton(modes, limit):
    """Independently use the Adams-operation recursion for exterior powers."""
    levels = [Counter({(0, 0, 0, 0, 0): 1})]
    for degree in range(1, limit + 1):
        numerator = Counter()
        for power in range(1, degree + 1):
            for weight, multiplicity in modes.items():
                shift = tuple(power * x for x in weight)
                coefficient = (-1) ** (power - 1) * multiplicity
                for old_weight, count in levels[degree - power].items():
                    numerator[shift_sum(old_weight, shift)] += coefficient * count
        assert all(count >= 0 and count % degree == 0 for count in numerator.values())
        levels.append(Counter({
            weight: count // degree for weight, count in numerator.items() if count
        }))
    return levels


def color_fibers(character):
    fibers = defaultdict(Counter)
    for weight, multiplicity in character.items():
        fibers[weight[:3]][weight[3:]] = multiplicity
    return fibers


def su2_pairing(character, weak_doublet=False):
    """Extract the weak and left-spin representations matching the lepton."""
    highest = int(weak_doublet)
    return sum(
        (-1) ** (weak_step + spin_step) *
        character[highest + 2 * weak_step, highest + 2 * spin_step]
        for weak_step, spin_step in product(range(2), repeat=2)
    )


def parity(order):
    return (-1) ** sum(
        left > right for i, left in enumerate(order) for right in order[i + 1:]
    )


def color_targets():
    # The U(3) character of nine color fundamentals contains an SU(3)
    # singlet precisely in its det**3 coefficient.
    rho = (2, 1, 0)
    for order in permutations(range(3)):
        yield tuple(3 + rho[i] - rho[order[i]] for i in range(3)), parity(order)


def sector_count(q_char, u_char, d_char, lepton):
    q_fibers, u_fibers, d_fibers = map(color_fibers, (q_char, u_char, d_char))
    projected_q = {
        colors: su2_pairing(weights, lepton == "L") for colors, weights in q_fibers.items()
    }
    target_spin = int(lepton == "E")
    total = 0
    for color_target, sign in color_targets():
        for q_colors, q_count in projected_q.items():
            if not q_count:
                continue
            for u_colors, u_weights in u_fibers.items():
                d_colors = tuple(t - q - u for t, q, u in zip(color_target, q_colors, u_colors))
                if d_colors not in d_fibers:
                    continue
                d_weights = d_fibers[d_colors]
                right = sum(
                    multiplicity * (
                        d_weights[0, target_spin - spin] -
                        d_weights[0, target_spin + 2 - spin]
                    )
                    for (_, spin), multiplicity in u_weights.items()
                )
                total += sign * q_count * right
    return total


def coefficients_by_integral(q_char, u_char, d_char, lepton):
    """Independent projections with squared Weyl denominators on the torus."""
    color_kernel = Counter()
    for a, b in product(permutations((2, 1, 0)), repeat=2):
        color_kernel[tuple(3 + x - y for x, y in zip(a, b))] += parity(a) * parity(b)
    denominator_su2 = {0: 2, -2: -1, 2: -1}
    with_doublet = Counter()
    for weight, coefficient in denominator_su2.items():
        for offset in (-1, 1):
            with_doublet[weight + offset] += coefficient
    weak_kernel = left_kernel = with_doublet if lepton == "L" else denominator_su2
    right_kernel = with_doublet if lepton == "E" else denominator_su2

    right_fibers = defaultdict(Counter)
    for u_weight, u_count in u_char.items():
        for d_weight, d_count in d_char.items():
            colors = shift_sum(u_weight[:3], d_weight[:3])
            right_fibers[colors][u_weight[4] + d_weight[4]] += u_count * d_count

    numerator = 0
    for target, color_coefficient in color_kernel.items():
        for q_weight, q_count in q_char.items():
            left = weak_kernel.get(q_weight[3], 0) * left_kernel.get(q_weight[4], 0)
            if not left:
                continue
            complement = tuple(t - q for t, q in zip(target, q_weight[:3]))
            right = sum(
                right_fibers[complement][spin] * weight for spin, weight in right_kernel.items()
            )
            numerator += color_coefficient * left * right * q_count
    normalizer = 6 * 2**3
    assert numerator >= 0 and numerator % normalizer == 0
    return numerator // normalizer


def field_contents():
    # B=+3 selects nine color triplets. Labels E and Ec are conjugates,
    # as are L and Lc. These numbers use the fields, not outgoing particles.
    leptons = {"L": (-3, 1, 1), "Lc": (3, 0, -1),
               "E": (-6, 0, 1), "Ec": (6, 1, -1)}
    rows = []
    for lepton, (integer_y, left_handed, lepton_number) in leptons.items():
        for q, u in product(range(10), repeat=2):
            d = 9 - q - u
            if d < 0 or q + 4 * u - 2 * d + integer_y:
                continue
            if (q + left_handed) % 2 or (9 - q + 1 - left_handed) % 2:
                continue
            assert (q + int(lepton in {"L", "Lc"})) % 2 == 0
            rows.append((lepton, lepton_number, q, u, d))
    return rows


def verify():
    rows = field_contents()
    assert len(rows) == 9 and all(row[1] == 1 for row in rows)
    results = [
        {"lepton": lepton, "Q": q, "U": u, "D": d, "multiplicities": []}
        for lepton, _, q, u, d in rows
    ]
    for families in (1, 2, 3):
        q_modes, r_modes = quark_modes(families, True), quark_modes(families, False)
        q_levels = exterior_by_product(q_modes, 8)
        r_levels = exterior_by_product(r_modes, 5)
        assert q_levels == exterior_by_newton(q_modes, 8)
        assert r_levels == exterior_by_newton(r_modes, 5)
        assert [sum(level.values()) for level in q_levels] == [
            comb(12 * families, degree) for degree in range(9)
        ]
        assert [sum(level.values()) for level in r_levels] == [
            comb(6 * families, degree) for degree in range(6)
        ]
        for row, (lepton, _, q, u, d) in zip(results, rows):
            count = sector_count(q_levels[q], r_levels[u], r_levels[d], lepton)
            independent = coefficients_by_integral(q_levels[q], r_levels[u], r_levels[d], lepton)
            assert count == independent >= 0
            row["multiplicities"].append(families * count)
    totals = [sum(counts) for counts in zip(*(row["multiplicities"] for row in results))]
    return {
        "baryon_number": 3, "canonical_dimension": 15, "lepton_number": 1,
        "generations": [1, 2, 3], "sectors": results, "totals": totals,
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2, sort_keys=True))
