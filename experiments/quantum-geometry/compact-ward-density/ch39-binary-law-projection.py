"""Exact total-variation projection with the low detector law held fixed."""

from fractions import Fraction as Q
from math import lcm
from pathlib import Path
from runpy import run_path


def project_high_law(high, low, click_high, click_low):
    """Return the distance and one compatible high law for rational inputs."""
    click_high, click_low = Q(click_high), Q(click_low)
    assert 0 <= click_low < click_high <= 1
    assert len(high) == len(low) and sum(high) == sum(low) == 1
    assert min(high) >= 0 and min(low) >= 0
    lower_ratio = (1-click_high) / (1-click_low)
    lower = tuple(lower_ratio * value for value in low)
    upper = tuple(click_high / click_low * value if click_low else 1 for value in low)
    excess = sum(max(0, value-cap) for value, cap in zip(high, upper))
    shortage = sum(max(0, floor-value) for value, floor in zip(high, lower))
    projected = [max(floor, min(cap, value))
                 for value, floor, cap in zip(high, lower, upper)]

    mass = 1 - sum(projected)
    for index, (floor, cap) in enumerate(zip(lower, upper)):
        if mass > 0:
            change = min(mass, cap-projected[index])
        else:
            change = max(mass, floor-projected[index])
        projected[index] += change
        mass -= change
    assert mass == 0
    return max(excess, shortage), tuple(projected)


def simplex_grid(total):
    for first in range(total + 1):
        for second in range(total - first + 1):
            yield (Q(first, total), Q(second, total), Q(total-first-second, total))


def check_grid(click_high, click_low, feedback):
    """Compare projection against all compatible points on an exact grid."""
    records = tuple(simplex_grid(4))
    lower_ratio = (1-click_high)/(1-click_low)
    upper_ratio = click_high/click_low if click_low else Q(1)
    denominator = 4*lcm(lower_ratio.denominator, upper_ratio.denominator)
    for low in records:
        compatible = tuple(candidate for candidate in simplex_grid(denominator)
                           if feedback["recover_branches"](click_high, click_low, candidate, low)
                           is not None)
        for high in records:
            expected = min(feedback["total_variation"](high, entry) for entry in compatible)
            distance, witness = project_high_law(high, low, click_high, click_low)
            assert expected == distance == feedback["total_variation"](high, witness)
            assert feedback["recover_branches"](click_high, click_low, witness, low) is not None
    return len(records)**2


def main():
    folder = Path(__file__).resolve().parent
    feedback = run_path(str(folder / "ch39-single-bit-retarded-feedback.py"))
    confidence = run_path(str(folder / "ch39-binary-calibration-confidence.py"))
    high_upper, low_lower, event_margin, _ = confidence["rare_event_certificate"]()
    checked = sum(check_grid(high, low, feedback) for high, low in (
        (Q(2, 3), Q(1, 3)),
        (Q(1, 2), Q(1, 4)),
        (Q(1), Q(1, 3)),
        (Q(2, 3), Q(0)),
        (Q(1), Q(0)),
    ))

    low = (Q(1, 10), Q(1, 10), Q(3, 10), Q(1, 2))
    high = (Q(1, 4), Q(3, 10), Q(1, 20), Q(2, 5))
    distance, witness = project_high_law(high, low, Q(2, 3), Q(1, 3))
    assert distance == feedback["total_variation"](high, witness) == Q(3, 20)
    assert feedback["recover_branches"](Q(2, 3), Q(1, 3), witness, low) is not None
    assert project_high_law((0, 1), (1, 0), 1, 0) == (0, (0, 1))

    rare_high = (Q(1, 50), Q(49, 50))
    rare_low = (Q(1, 100), Q(99, 100))
    distance, _ = project_high_law(rare_high, rare_low, high_upper, low_lower)
    assert distance == Q(17, 4150) > event_margin
    print(f"{checked} three-bin projections agree with exact grid enumeration")
    print("four-bin joint excess gives exact distance 3/20")
    print(f"rare-event population distance {distance}, finite-count lower bound {event_margin}")


if __name__ == "__main__":
    main()
