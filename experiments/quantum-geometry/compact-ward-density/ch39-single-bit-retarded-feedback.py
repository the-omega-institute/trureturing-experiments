"""Exact detector-law comparison for the calibrated single-bit feedback model."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def click_rates():
    coin = (Q(233, 468), Q(425, 468), Q(425, 468), Q(425, 468)) + (Q(3, 4),)*4
    # Squared coordinate amplitudes of the two normalized columns, times 13.
    high = (0, 1, 4, 4, 1, 1, 1, 1)
    low = (9, 0, 0, 0, 1, 1, 1, 1)
    assert sum(high) == sum(low) == 13
    return tuple(Q(3, 52)*sum(w*n for w, n in zip(coin, prep)) for prep in (high, low))


def mixture(probability, law0, law1):
    return tuple((1-probability)*a + probability*b for a, b in zip(law0, law1))


def recover_branches(ph, pl, high, low):
    gap = ph-pl
    law0 = tuple((ph*b-pl*a)/gap for a, b in zip(high, low))
    law1 = tuple(((1-pl)*a-(1-ph)*b)/gap for a, b in zip(high, low))
    if any(q < 0 for q in (*law0, *law1)):
        return None
    assert sum(law0) == sum(law1) == 1
    assert mixture(ph, law0, law1) == high
    assert mixture(pl, law0, law1) == low
    return law0, law1


def total_variation(high, low):
    return sum(abs(a-b) for a, b in zip(high, low))/2


def main():
    ph, pl = click_rates()
    midpoint = (ph+pl)/2
    assert (ph, pl, midpoint) == (Q(1743, 2704), Q(1167, 2704), Q(1455, 2704))
    gap = ph-pl
    assert gap == Q(36, 169)

    folder = Path(__file__).resolve().parent
    retarded = run_path(str(folder / "ch39-tracefree-retarded.py"))
    rotation = run_path(str(folder / "ch39-signed-rotation-contrast.py"))
    # A record at t=0 at the origin triggers W(t-4,x). All support has t>=2
    # and |x|<=sqrt(3) in unit-speed coordinates.
    trigger_delay = 4
    assert (trigger_delay-2)**2 > 3
    responses = []
    for time in (trigger_delay-Q(9, 8), trigger_delay+Q(1, 8)):
        scale = rotation["scaled_tide"](retarded["scaled_retarded_cross"], 40,
                                        float(time-trigger_delay), 24, 1, 1/4000)
        responses.append(tuple(scale*float(bit-midpoint) for bit in (0, 1)))
    for bit in (0, 1):
        retarded["check_stress_symbol"](bit-midpoint)
    assert responses[0] == (0, 0)
    assert responses[1][0] > 0 > responses[1][1]

    # Perfectly resolved detector bins at the pulse attain the TV bound.
    low_bin, high_bin = ((Q(1), Q(0)), (Q(0), Q(1)))
    laws = tuple(mixture(p, low_bin, high_bin) for p in (ph, pl))
    assert total_variation(*laws) == gap
    assert recover_branches(ph, pl, *laws) == (low_bin, high_bin)
    # Randomizing the command independently of preparation and bit
    # replaces both click probabilities by the command probability.
    command_probability = Q(2, 5)
    for p in (ph, pl):
        marginalized = (1-p)*command_probability + p*command_probability
        assert mixture(marginalized, low_bin, high_bin) == (Q(3, 5), Q(2, 5))

    # A small difference in a rare bin can violate the likelihood ratio.
    rare_high, rare_low = (Q(2, 100), Q(98, 100)), (Q(1, 100), Q(99, 100))
    ratio_limits = ((1-ph)/(1-pl), ph/pl)
    assert ratio_limits == (Q(961, 1537), Q(581, 389))
    assert total_variation(rare_high, rare_low) == Q(1, 100) < gap
    assert rare_high[0] > ratio_limits[1]*rare_low[0]
    assert recover_branches(ph, pl, rare_high, rare_low) is None

    print(f"centered click probabilities: high {ph}, low {pl}, gap {gap}")
    print(f"retarded tide before wavefront {responses[0]}, at the pulse {responses[1]}")
    print(f"TV cap {gap} is attained; event likelihood ratio in [{ratio_limits[0]}, {ratio_limits[1]}]")
    print("rare-bin rejection and randomized-command null pass")


if __name__ == "__main__":
    main()
