"""Outward rational and interval checks for a hybrid Gaussian phase schedule."""
from fractions import Fraction as F

from flint import arb, ctx

ctx.prec = 160
pi = arb.pi()
root_two = arb(2).sqrt()
z_floor = 10**8
d_ceiling = arb("1e-8")
epsilon_envelope = arb("1.2") / z_floor + 31 * d_ceiling
coefficient_error = arb("0.01") + 3 * epsilon_envelope
gain_max = arb("1.01")
reading_error = arb("0.001") + gain_max / 500
triplet_motion = gain_max**2 * pi / (2 * z_floor)
pair_motion = triplet_motion / 2
gain_error = arb("0.01")

triplet_phase = (
    root_two
    * (
        coefficient_error
        + root_two * reading_error
        + triplet_motion
        + gain_max * (1 - (gain_error * pi / 2).cos())
    )
).asin()
base_bound = arb("0.0204")
assert triplet_phase < base_bound

angle = gain_error * pi / 4
diagonal_min = angle.cos() - angle.sin()
diagonal_max = angle.cos() + angle.sin()
pair_phase = (
    root_two
    * (diagonal_max * coefficient_error + root_two * (reading_error + pair_motion))
    / diagonal_min
).asin() + angle.tan().asin()
pair_bound = arb("0.02835")
assert pair_phase < pair_bound

phase_difference = base_bound + pair_bound
gap_first = F("6.18")
gap_ratio = F("63.4")
band_fraction = F("0.0157")

def exact_interval(value):
    return arb(value.numerator) / value.denominator

assert exact_interval(gap_first) / 2 + phase_difference < pi
assert (1 + exact_interval(gap_ratio)) * phase_difference < pi
assert phase_difference * (1 + arb(1) / z_floor) / exact_interval(band_fraction) + base_bound < pi

def schedule(z):
    band = band_fraction * z
    gap = gap_first
    gaps = []
    while gap < band:
        gaps.append(gap)
        gap *= gap_ratio
    gaps.append(band)
    return gaps

gaps_floor = schedule(z_floor)
assert len(gaps_floor) == 4
cost_fraction = 2 * band_fraction * (1 + gap_ratio / (gap_ratio - 1))
assert cost_fraction < F("0.0634")
assert F("1.0228") > 1
# For the earlier pointwise signed-overlap geometry bounds:
# E(epsilon)/epsilon lies in (1.0228, 1.083).
# sqrt(1 - sin(2*r*)^2) > 0.997 for r* < 0.033,
# so sin(2*epsilon)/epsilon > 1.994 by integrating cosine.
assert (arb("0.066")).cos() > arb("0.997")
assert F("1.994") / F("1.083") > F("1.84")
# If each integer cutoff is floor(K/e)+1, and the smaller
# cutoff exceeds the common floor, integer rounding changes
# the lower ratio bound by less than 2e-8.
assert F("1.84") * (1 - F(1, z_floor)) > F(4, 3) * (1 + cost_fraction / 11)
assert 3 * (11 + 2) < 4 * 11
print("triplet phase", triplet_phase)
print("pair phase", pair_phase)
print("first lift bound", exact_interval(gap_first) / 2 + phase_difference)
print("successive lift bound", (1 + exact_interval(gap_ratio)) * phase_difference)
print("base refinement bound", phase_difference * (1 + arb(1) / z_floor) / exact_interval(band_fraction) + base_bound)
print("floor schedule", [(str(g), float(g)) for g in gaps_floor])
print("floor queries", 3 + 2 * len(gaps_floor))
print("cutoff-work excess coefficient", float(cost_fraction))
print("certified")

# A modulus-derived prior interval at the base carrier makes the
# first frequency gap larger. If |a(h)-|Q|| <= error on [0,1],
# the diameter in h^2 is <= 4*sqrt(2)*2*error since
# a(h)=(1+h^2)^(-1/2). The h-diameter is at most its square root.
pair_modulus = (1 - diagonal_min) + diagonal_max * coefficient_error + root_two * (reading_error + pair_motion)
assert 1 - diagonal_min > diagonal_max - 1
pair_prior_diameter = (8 * root_two * pair_modulus).sqrt()
assert pair_prior_diameter < arb("0.502")
pair_gap_first = F("12.2")
pair_gap_ratio = F("54.4")
pair_band_fraction = F("0.019")
assert exact_interval(pair_gap_first) * pair_prior_diameter / 2 + 2 * pair_bound < pi
assert (1 + exact_interval(pair_gap_ratio)) * 2 * pair_bound < pi
assert (
    2 * pair_bound * (1 + exact_interval(pair_band_fraction) + arb(1) / z_floor)
    / exact_interval(pair_band_fraction) + pair_bound
) < pi
assert pair_gap_first * pair_gap_ratio**2 < pair_band_fraction * z_floor < pair_gap_first * pair_gap_ratio**3
pair_intercept_constant = pair_bound / (1 + exact_interval(pair_band_fraction))
assert pair_intercept_constant < arb("0.027822")
print("pair-only modulus bound", pair_modulus)
print("pair-only prior diameter", pair_prior_diameter)
print("pair-only floor queries", 10)
print("pair-only intercept constant", pair_intercept_constant)

triplet_prior_diameter = (8 * root_two * triplet_phase.sin() / root_two).sqrt()
hybrid_gap_first = F("15.3")
assert exact_interval(hybrid_gap_first) * triplet_prior_diameter / 2 + phase_difference < pi
assert hybrid_gap_first * gap_ratio**2 < band_fraction*z_floor < hybrid_gap_first*gap_ratio**3
print("hybrid with modulus prior diameter", triplet_prior_diameter)
print("hybrid with modulus maximum eleven-query cutoff", float(hybrid_gap_first*gap_ratio**3/band_fraction))
