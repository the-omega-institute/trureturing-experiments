"""Verify exact collisions on both first-time flanks at lower speed ratios."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path



# Plateau boundaries and reports are in millionths.
NEAR_FINISH_BOUNDARIES = range(333750, 333776, 5)
NEAR_FINISH_REPORTS = (
    (Fraction(159, 25), (-273270, -273270, -273275, -273280, -273280), 583),
    (Fraction(25443, 4000), (-273270, -273270, -273270, -273275, -273280), 589),
)


def main():
    original = Path(__file__).with_name("native-seam-turn-early-reading-obstruction.py")
    check = run_path(str(original))["check"]
    for ratio, start, count in (
        (Fraction(159, 25), 334250, 276),
        (Fraction(25443, 4000), 334200, 507),
    ):
        boundaries = [Fraction(tick, 10**6) for tick in range(start, 334301, 5)]
        assert boundaries[-1] == Fraction(3343, 10000)
        visited, overlap = check(Fraction(-3943, 10000), boundaries, ratio_value=ratio)
        assert visited == count
        assert overlap > 0

    boundaries = [Fraction(tick, 10**6) for tick in NEAR_FINISH_BOUNDARIES]
    assert boundaries[0] == Fraction(267, 800) and boundaries[-1] == Fraction(13351, 40000)
    for ratio, reports, expected_count in NEAR_FINISH_REPORTS:
        visits = 0
        minimum = 1
        for left, right, report in zip(boundaries[:-1], boundaries[1:], reports, strict=True):
            count, overlap = check(
                Fraction(report, 10**6), [left, right],
                ratio_value=ratio, extra_first_position=True,
            )
            visits += count
            minimum = min(minimum, overlap)
        assert visits == expected_count and minimum > 0
        print(f"PASS exact near-finish flank at {ratio}: {visits} rectangles, minimum overlap {minimum}.")


if __name__ == "__main__":
    main()
