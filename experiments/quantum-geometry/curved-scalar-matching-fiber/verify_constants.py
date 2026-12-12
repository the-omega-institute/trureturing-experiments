from fractions import Fraction as Q
from pathlib import Path
import json
import sys


def check(condition, name):
    if not condition:
        raise ValueError(name)


data = json.loads(Path(sys.argv[1]).read_text())
species = [(Q(a), Q(alpha), Q(c)) for a, alpha, c in data["species"]]
p = Q(data["p_min"])
cap = Q(data["occupation_cap"])
delta = Q(data["metric_guard"])
eta = Q(data["mode_guard"])
masses = data["auxiliary_masses"]
pi_lower, pi_upper = Q(157, 50), Q(22, 7)
sqrt_two_upper = Q(99, 70)
check(sqrt_two_upper**2 > 2, "directed bound on sqrt(2)")

moments = [
    sum(c * alpha**2 for a, alpha, c in species),
    sum(c * alpha * a for a, alpha, c in species),
    sum(c * alpha**2 * a for a, alpha, c in species),
    sum(c * alpha**3 for a, alpha, c in species),
]
check(moments == [0, 0, 0, 0], "vacuum symbol cancellation")
inverse_mass_moments = [sum(c / a**j for a, alpha, c in species) for j in (1, 2)]
vacuum_limit = sum(c * a**2 * (1 + 2*alpha - alpha**2/2) for a, alpha, c in species)
check(vacuum_limit == Q(data["vacuum_multiplier_lower"]), "flat multiplier limit")

sqrt_cap_upper = Q(27, 4)
energy_bound = sqrt_cap_upper * (1 + delta) / pi_lower + delta
check(sqrt_cap_upper**2 > data["energy_cap"], "directed sqrt cap")
check(energy_bound**2 < 5, "curved energy implies two-mode overlap")
overlap_floor = Q(7, 10)
check(overlap_floor**2 < Q(1, 2), "overlap")
detuning_sq = sum((pi_upper/2 * (1 + Q(j*j, 2)) + 2*j)**2 for j in masses)
check(detuning_sq < 100, "two-mode detuning")

# For |d| <= k <= 1, l=p+d, E_soft <= 2, E_hard <= p+2.
# These checks use monotonic factors in 1/p, evaluated at the left endpoint.
l0_over_p = Q(1, 2) + 2/p
l_delta_over_p = Q(9, 4)/p * (1 + eta)**2
derivative_product_eta = Q(3, 2) * 2 * (p + 2)/p
first_jet_h_delta = Q(1, 2) * (1 + eta)**2 * (p + 4)/p
check(l0_over_p <= 1, "flat occupied coefficient")
check(l_delta_over_p <= 1, "curved occupied coefficient")
check(derivative_product_eta <= 6, "occupied derivative product")
check(first_jet_h_delta <= 3, "occupied H term")
occupied_coeff = dict(C_g=1+3, C_m=3+6)
check(occupied_coeff == data["compact_occupation_loss_coefficients"], "occupied row loss")
squares_factor = 4 * Q(2, 3) * cap
flat_occupied_shift = squares_factor * 4**2
two_occupied_error_per_e = 2 * squares_factor * 9
check(flat_occupied_shift == Q(1, 12), "flat occupation debit per capped species")
check(two_occupied_error_per_e == Q(3, 32), "integrated two-species error")

aux_delta_cap = Q(1, 4)
# For z >= 0, the ratio of successive terms in the exponential tail from
# z**2/2! is no larger than z/3. Convexity then bounds the Duhamel error.
z = max(Q(j) + 1/Q(j) for j in masses) * pi_upper/2 * aux_delta_cap
exp_upper = 1 + z + z**2 / (2*(1-z/3))
check(z < 3 and exp_upper < 3, "Duhamel exponential")
check((exp_upper - 1)/aux_delta_cap < 8, "Duhamel difference")
aux_delta = sqrt_two_upper * (11 + 8/p + 44/p)
aux_eta = sqrt_two_upper * (4 + 4/p * Q(15, 4))
check(aux_delta < 18 and aux_eta < 7, "auxiliary row coefficients")
check(18*sqrt_two_upper < 26 and 7*sqrt_two_upper < 10, "auxiliary vector coefficients")
aux_coeff = dict(C_g=26, C_m=10)
check(aux_coeff == data["auxiliary_loss_coefficients"], "auxiliary vector loss")
auxiliary_loss_per_d = 6 * overlap_floor
compact_coeff = {
    key: two_occupied_error_per_e * occupied_coeff[key] + auxiliary_loss_per_d * aux_coeff[key]
    for key in occupied_coeff
}

endpoint_overlap = overlap_floor - 10/p
flat_floor = 3*endpoint_overlap**2 - 2*flat_occupied_shift + vacuum_limit/p
finite_budget = Q(data["finite_band_loss_budget"])
floor = flat_floor - finite_budget
check(endpoint_overlap > 0 and flat_floor == Q(61, 120), "flat endpoint")
check(floor == Q(data["claimed_finite_band_floor"]) == Q(1, 2) + Q(1, 240), "finite floor")

vacuum_power = data["vacuum_momentum_power"]
check((vacuum_power - 1)*p > 1, "monotonicity of (1+p)^n/p")
growing_power = Q(2, vacuum_power - 1)
growing_factor = (1 + 1/p)**vacuum_power
split_budget = Q(data["growing_band_loss_per_term"])
check(growing_power == Q(1, 2) and 2*split_budget == finite_budget, "growing band budget")

receipt = dict(
    probe_vacuum_moments=moments,
    probe_inverse_mass_moments=inverse_mass_moments,
    flat_multiplier_limit=vacuum_limit,
    curved_energy_derivative_upper=energy_bound,
    detuning_numerator_norm_squared_upper=detuning_sq,
    duhamel_exp_upper=exp_upper,
    occupation_shift_per_negative_species=flat_occupied_shift,
    occupation_error_per_e=two_occupied_error_per_e,
    auxiliary_loss_per_vector_error=auxiliary_loss_per_d,
    compact_loss_coefficients=compact_coeff,
    flat_endpoint=flat_floor,
    finite_band_loss_budget=finite_budget,
    verified_floor=floor,
    growing_band_power=growing_power,
    growing_vacuum_factor=growing_factor,
    growing_each_loss_budget=split_budget,
)
print(json.dumps(receipt, default=str, sort_keys=True, allow_nan=False))
