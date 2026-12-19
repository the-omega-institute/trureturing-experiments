#!/usr/bin/env python3
"""Audit the common Pell terminal log-ratio slope and maximizer bounds."""
import json
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run this certificate with assertions enabled")


def shape_slope(ratio):
    return 2 * ratio * (1 - ratio) / ((1 + ratio) * (1 + ratio**2))


def main():
    c_min, c_max = F(16257, 20000), F(203233, 250000)
    radial, side = F(1, 4), F(137, 10000)
    bs, bt, bh = F(23, 100), F(9, 500), F(1, 200)
    e_max = (1 - c_min) / (1 + c_min)
    scale, side_min, mob = F(101, 100), F(89, 100), F(3, 25)
    gamma = F(11, 100)

    assert (1 - e_max) / (1 + e_max * side) >= side_min
    assert (1 - e_max * side) / (1 + e_max * side) >= side_min
    assert (1 + e_max * side) <= scale
    assert (e_max + side) / (1 + e_max * side) <= mob
    assert (1 - e_max * side)**-2 <= scale
    assert e_max / (1 - e_max * side) <= gamma
    assert max(side, c_max) < 1

    mass_min = 1 - radial**2
    denom = 1 + mass_min * c_min**2
    denom_side = 1 + mass_min * side_min**2
    assert denom >= F(8, 5)
    log_speed_min = 1 - gamma * bh
    assert log_speed_min > 0

    z_s, z_t, z_h = F(13, 25), F(11, 50), F(11, 50)
    y_cap, y_x = F(103, 100), F(13, 25)
    assert 2 * radial * scale**2 <= z_s
    assert 2 * scale**2 * e_max <= z_t and 2 * scale * e_max <= z_h
    assert scale**2 <= y_cap and scale**2 / 2 <= y_x

    side_z_total = z_s * bs + z_t * bt + z_h * bh + (scale**2 - side_min**2) / 2
    row3_z_total = 2 * radial * bs + (1 - c_min**2) / 2
    side_slope = 2 * side_z_total / denom_side**2 / log_speed_min
    row3_slope = 2 * row3_z_total / denom**2
    assert max(side_slope, row3_slope) < bs

    y_total = z_s * bs + z_t * bt + z_h * bh + y_x
    z_total = max(side_z_total, row3_z_total)
    numerator = mob**2 * (1 + y_cap)
    numerator_slope = 2 * mob * scale * (bt + y_cap * bh) + mob**2 * y_total
    t_slope = (numerator_slope / denom + numerator * z_total / denom**2) / log_speed_min
    h_slope = mob * scale * (bt + bh) / log_speed_min
    assert t_slope < bt and h_slope < bh

    last_side_radial = max(2 / denom_side - 1, 1 - 2 / (1 + scale**2))
    general_error = 2 * radial * bs / (1 - radial**2) + 2 * bt
    side_error = 2 * last_side_radial * side_slope / (1 - last_side_radial**2) + 2 * bt
    assert general_error < shape_slope(F(2, 3))
    assert side_error < shape_slope(F(5, 6))
    assert F(15, 2) / (1 + side)**2 > F(36, 5)

    print(json.dumps({
        "retention": [str(c_min), str(c_max)],
        "slope_caps": [str(bs), str(bt), str(bh)],
        "general_ratio_maximizer_window": ["2/3", "3/2"],
        "side_ending_ratio_maximizer_window": ["5/6", "6/5"],
        "general_log_score_margin": str(shape_slope(F(2, 3)) - general_error),
        "side_ending_log_score_margin": str(shape_slope(F(5, 6)) - side_error),
    }, indent=2))


if __name__ == "__main__":
    main()
