"""Check three-slot command contrasts with causal tails and detector noise."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
from runpy import run_path


def angular_law(density):
    """Fourier coefficients by flag pattern, using uniform angle on active slots."""
    law = Counter()
    for (left, right), weight in density.items():
        flags = tuple(mode == 0 for mode in left)
        if flags == tuple(mode == 0 for mode in right):
            harmonics = tuple((m - n) // 2 for m, n in zip(left, right))
            law[flags, harmonics] += weight
    return law


def marginal(law, slots):
    retained = set(slots)
    result = Counter()
    for (flags, harmonics), weight in law.items():
        if all(index in retained or harmonic == 0 for index, harmonic in enumerate(harmonics)):
            pattern = tuple(flags[index] for index in slots)
            frequencies = tuple(harmonics[index] for index in slots)
            result[pattern, frequencies] += weight
    return result


def cosine_moment(power, harmonic, flag):
    """Integrate cos(2θ)^power times exp(2i·harmonic·θ)."""
    if flag:
        return int(power == 0)
    if abs(harmonic) > power or (power + harmonic) % 2:
        return 0
    return Q(comb(power, (power + harmonic) // 2), 2**power)


def product_mean(law, readings):
    """Integrate a product of three readout polynomials in the cosine values."""
    mean = Q(0)
    for terms in product(*(reading.items() for reading in readings)):
        powers = tuple(map(sum, zip(*(powers for powers, _ in terms))))
        coefficient = prod(coefficient for _, coefficient in terms)
        for (flags, harmonics), weight in law.items():
            mean += coefficient * weight * prod(
                cosine_moment(power, harmonic, flag)
                for power, harmonic, flag in zip(powers, harmonics, flags)
            )
    return mean


def command_gap(laws, readings):
    return product_mean(laws[1], readings) - product_mean(laws[-1], readings)


def check_flagged_law(laws):
    difference = Counter(laws[1])
    difference.subtract(laws[-1])
    active = (False,) * 3
    assert {key: value for key, value in difference.items() if value} == {
        (active, (1,) * 3): Q(1, 8),
        (active, (-1,) * 3): Q(1, 8),
    }
    for size in range(3):
        for slots in combinations(range(3), size):
            assert marginal(laws[1], slots) == marginal(laws[-1], slots)
    assert marginal(laws[1], ())[(), ()] == 1


def check_tails_and_noise(laws):
    constant = (0, 0, 0)
    x1, x2, x3 = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    isolated = ({x1: 1}, {x2: 1}, {x3: 1})
    unit_gap = command_gap(laws, isolated)
    assert unit_gap == Q(1, 32)

    # Each slot retains a constant own gain and any additive earlier-slot terms.
    with_tails = (
        {x1: 2, constant: 7},
        {x2: -3, x1: 5, (2, 0, 0): Q(7, 3), constant: -1},
        {x3: 4, x1: -2, x2: 11, (1, 1, 0): 3, (0, 3, 0): -6, constant: 3},
    )
    tail_gap = command_gap(laws, with_tails)
    assert tail_gap == 2 * -3 * 4 * unit_gap == Q(-3, 4)

    # A shared two-point noise draw has correlated and nonzero-mean components.
    fixed_noise_gap = Q(0)
    for draw in (-1, 1):
        noise = (1 + draw, 2 - draw, -3 + 2 * draw)
        readings = tuple({**row, constant: row[constant] + offset}
                         for row, offset in zip(with_tails, noise))
        fixed_noise_gap += command_gap(laws, readings) / 2
    assert fixed_noise_gap == tail_gap

    # Both additive noises have zero mean conditional on the angle values.
    # Their conditional cross moment is x2*x3, which contributes to the contrast.
    dependent_noise_gap = Q(0)
    for draw in (-1, 1):
        readings = ({x1: 1}, {x2: 1, constant: draw}, {x3: 1, (0, 1, 1): draw})
        dependent_noise_gap += command_gap(laws, readings) / 2
    assert dependent_noise_gap == 2 * unit_gap == Q(1, 16)

    print(f"All proper flagged marginals agree, with three-cosine gap {unit_gap}")
    print(f"Causal linear and nonlinear earlier-slot tails give gain-scaled gap {tail_gap}")
    print(f"Common correlated noise preserves {fixed_noise_gap}")
    print(f"Angle-dependent noise with zero conditional means gives gap {dependent_noise_gap}")


def main():
    folder = Path(__file__).resolve().parent
    baseline = run_path(str(folder / "ch39-angular-recoil-store.py"))
    repeat = run_path(str(folder / "ch39-rotor-contrast-lifetime.py"))
    state = baseline["pure_density"]((-3, 3))
    laws = {command: angular_law(repeat["joint_record_density"](state, 4, command))
            for command in (-1, 1)}
    check_flagged_law(laws)
    check_tails_and_noise(laws)
    pulse = run_path(str(folder / "ch39-causal-elastic-shear.py"))
    earliest_arrival = pulse["PULSE_TIME"] - pulse["PULSE_WIDTH"] - 1
    latest_future_phase = pulse["PULSE_TIME"] - 3
    assert (latest_future_phase, earliest_arrival) == (1, Q(47, 16))
    assert latest_future_phase < earliest_arrival
    print(f"Later slots are silent at phase {latest_future_phase} before onset {earliest_arrival}")


if __name__ == "__main__":
    main()
