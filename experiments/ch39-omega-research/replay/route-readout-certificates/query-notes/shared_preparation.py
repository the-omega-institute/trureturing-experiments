"""Two unlabelled returns on fresh signals prepared along one hidden ray."""
from pathlib import Path
import runpy

from flint import fmpq

protocol = runpy.run_path(str(Path(__file__).with_name("conditional_returns.py")))
one_step_rates = []
for ray in protocol["rays"]:
    vector = protocol["coords"](ray)
    projection = (vector.transpose() * protocol["k"] * vector)[0, 0]
    one_step_rates.append((1 + projection) / 4)


def two_step_rates(correlation):
    return [rate + intercept - correlation * slope
            for rate, (intercept, slope) in zip(one_step_rates, protocol["lines"])]


def mean(values):
    return sum(values) / 12


def agreement(rates):
    return mean(rate**2 + (1 - rate)**2 for rate in rates)


def agreement_difference(correlation):
    return agreement(two_step_rates(correlation)) - agreement(one_step_rates)


root = fmpq(1705, 1819)
rates_at_root = two_step_rates(root)
assert mean(one_step_rates) == mean(rates_at_root) == fmpq(1, 4)
joint_change = mean(rate**2 for rate in rates_at_root) - mean(rate**2 for rate in one_step_rates)
assert joint_change == -fmpq(41717226411968879, 33087610000000000000000)
separation = min(abs(first - second) for first in one_step_rates for second in rates_at_root)
assert separation == fmpq(1584953, 11368750000)

# Each second-depth rate is affine in the correlation, hence the agreement
# difference is quadratic. Three evaluations recover all its coefficients.
left = agreement_difference(fmpq(-1))
right = agreement_difference(fmpq(1))
constant = agreement_difference(fmpq(0))
linear = (right - left) / 2
quadratic = (right + left) / 2 - constant
denominator = 60000000000000000
assert [v * denominator for v in (constant, linear, quadratic)] == [
    -492295796373, 363792263614, 6503951]
assert linear - 2 * quadratic > 0 and right < 0
mean_change_at_one = mean(two_step_rates(fmpq(1))) - mean(one_step_rates)
assert right / 2 + abs(mean_change_at_one) < 0
assert -right / 2 == fmpq(5354042867, 5000000000000000)
print("Cancellation: two-return change", joint_change)
print("Smallest cross-depth separation of conditional rates:", separation)
print("Agreement-difference coefficients:", constant, linear, quadratic)
print("Minimax gain over guessing for a single pair:", -right / 2)
