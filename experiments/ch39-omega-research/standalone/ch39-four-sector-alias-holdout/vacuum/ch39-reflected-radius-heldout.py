"""Replay the local nonnegative-energy and pure-two obstructions using Arb."""

from collections import Counter
from fractions import Fraction
from itertools import product
import json

from flint import acb, arb, ctx, __FLINT_VERSION__, __version__


ACTION = "1a0d471afb998e76471822706e48643404d6bf94"
CENSUS = "ff96ff0f69548b4e759fb0ce6e395c471e931b14"
REFERENCE = (2852211511, 4512085085374660267600152)
HOLDOUT = (766838725799, 934484258580389246494100978)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def bracket(left, right):
    return arb(left).union(arb(right))


def signed_lift(turns):
    lift = (turns + arb(1)/2).floor().unique_fmpz()
    require(lift is not None, "unique signed lift")
    return turns - arb(lift)


def zero_input(ordinal, left_tick, pi):
    left, right = (arb(tick) / 2**52 for tick in (left_tick, left_tick + 1))
    counts = [height.zeta_nzeros().unique_fmpz() for height in (left, right)]
    require(counts == [ordinal - 1, ordinal], "consecutive full-strip zero counts")
    signs = []
    for height in (left, right):
        theta = acb(arb(1)/4, height/2).lgamma().imag - height*pi.log()/2
        hardy = (acb(0, theta).exp() * acb(arb(1)/2, height).zeta()).real
        require(hardy < 0 or hardy > 0, "strict Hardy sign")
        signs.append(1 if hardy > 0 else -1)
    require(signs == [-1, 1], "Hardy sign change")
    height = left.union(right)
    a, b, c = ((1 - arb(j)/1734).acos() for j in (244, 724, 804))
    first = (b-a)*height/(2*pi)
    first -= first.floor()
    require(arb("0.505") < first < arb("0.995"), "stable first-clock branch")
    difference = -signed_lift((c-b)*height/(2*pi))
    prime_turns = {p: signed_lift(arb(p).log()*height/(2*pi)) for p in (2, 3)}
    data = {
        "ordinal": ordinal,
        "height_dyadic": [left_tick, left_tick + 1, -52],
        "strip_counts": list(map(int, counts)),
        "hardy_signs": signs,
        "first_clock": first.str(21),
        "signed_difference_clock": difference.str(21),
        "prime_turns": {p: t.str(21) for p, t in prime_turns.items()},
    }
    return difference, prime_turns, data


def lattice_sum():
    # Five-coordinate winding vectors modulo common translation.
    diameter = 12
    by_length = Counter()
    by_diameter = Counter()
    for coordinates in product(range(diameter + 1), repeat=5):
        if min(coordinates) != 0 or max(coordinates) == 0:
            continue
        by_diameter[max(coordinates)] += 1
        length = 5*sum(k*k for k in coordinates) - sum(coordinates)**2
        by_length[length] += 1
    require(all(by_diameter[j] == 20*j**3 + 10*j for j in range(1, diameter + 1)),
            "complete winding shells")
    total = sum(Fraction(125*count, length**3) for length, count in by_length.items())
    return arb(total.numerator)/total.denominator + arb(80)/diameter**2 + arb(20)/diameter**4


def main():
    ctx.prec, ctx.threads = 192, 1
    pi = arb.pi()
    temperature = arb(29)/21
    mass_ratio = arb(1)/20000000
    tau = temperature*mass_ratio**2
    v_reference = arb("5e-16")
    d_reference, ref_turns, reference = zero_input(*REFERENCE, pi)
    d, turns, holdout = zero_input(*HOLDOUT, pi)
    require(arb("93.41e-9") < d_reference < arb("93.42e-9"), "reference clock")
    require(arb("-6485.39e-9") < d < arb("-6485.37e-9"), "held-out clock")

    total = lattice_sum()
    matter_hessian = (6*(2*pi)**2/(16*arb(5).sqrt()*pi**8)) * 2214*total/4
    matter_radial = 153*4*mass_ratio**2*total/(16*arb(5).sqrt()*pi**6)
    require(matter_hessian < 17 and matter_radial < arb("2e-15"), "matter bounds")
    arm = (acb(0, 2*pi*d_reference).exp() - 1)/(temperature*mass_ratio)
    exponents = [
        (arm*acb(0, 2*pi*(ref_turns[2] + arb(j)/3)).exp()).real for j in range(3)
    ]
    weights = [m*k.exp() for m, k in zip((7, 6, 6), exponents)]
    log_partition = (sum(weights)/38).log()
    mean = sum(w*k for w, k in zip(weights, exponents))/sum(weights)
    reference_qw = tau*(2*log_partition - mean)
    # From V(0,b*) = v_reference and V_x(0,b*) = 0 at the reference.
    eight_a = 12*v_reference + reference_qw + arb(0, matter_radial.upper())
    require(0 < eight_a < arb("2.6e-14"), "reference calibration of 8a")

    x_bound = arb("0.2")
    h_bound = arb("2e-5")
    center_norm = arb(2).sqrt()*abs(d)
    theta_bound = arb("3e-5")
    require(center_norm + h_bound < theta_bound, "angular coordinate cap")
    require(arb(2).sqrt()*abs(d-d_reference) + arb("1e-5") < h_bound,
            "reference neighborhood lies inside angular domain")
    amplitude_max = 2*pi*theta_bound*x_bound.exp()/(temperature*mass_ratio)
    amplitude_sum_lower = (
        4*pi*abs(d)*(-x_bound).exp()/(temperature*mass_ratio)
        * (1 - (pi*theta_bound)**2/6)
    )
    # U is even and has global Hessian norm bounded by e^(12x)*matter_hessian.
    reflected_difference = (
        2*matter_hessian*(12*x_bound).exp()*center_norm*h_bound
        + 2*tau*(10*x_bound).exp()*amplitude_max
    )
    weight_lower = arb("0.49")
    require(1/(1+reflected_difference.exp()) > weight_lower, "both reflection weights")
    # |theta| <= theta_bound. The turns shift by theta/2 in the two-arm phase.
    positive_turns = bracket("0", "3e-5")/2
    negative_turns = bracket("-3e-5", "0")/2
    positive_two = (2*pi*(turns[2]+arb(1)/4+positive_turns)).cos()
    negative_three = (2*pi*(turns[3]-arb(1)/4+arb(2)/3+negative_turns)).cos()
    require(positive_two > arb("0.97") and negative_three > arb("0.97"),
            "branchwise test labels")
    for j in range(3):
        negative_two = (2*pi*(turns[2]-arb(1)/4+arb(j)/3+negative_turns)).cos()
        require(negative_two < arb("0.51"), "all negative-angle prime-two projections")

    # At least one branch coordinate theta is <= d < 0.
    log_competitor_ratio_lower = arb("0.46")*amplitude_sum_lower/2 - (arb(19)/4).log()
    require(log_competitor_ratio_lower > 220, "prime-three descent for the pure-two prior")

    # At any locally minimizing prior, tilting toward the indicated test label
    # on each branch gives Z_branch >= reflection_weight * Z_test_branch.
    thermal_bracket_lower = (
        arb("0.94")*weight_lower*amplitude_sum_lower - 2*(arb(19)/2).log() - 2*arb(2).log()
    )
    require(thermal_bracket_lower > 0, "positive thermal bracket")
    thermal_q_lower = tau*(-10*x_bound).exp()*thermal_bracket_lower
    matter_q_upper = matter_radial*(10*x_bound).exp()
    affine_q_upper = eight_a.upper()*(4*x_bound).exp()
    entropy_q_upper = 12*reflected_difference**2/8
    qv_lower = thermal_q_lower - matter_q_upper - affine_q_upper - entropy_q_upper
    require(qv_lower > arb("1e-13"), "radial necessary condition fails")
    result = {
        "action_commit": ACTION,
        "census_commit": CENSUS,
        "toolchain": {"python_flint": __version__, "flint": __FLINT_VERSION__, "arb_bits": ctx.prec},
        "reference": reference,
        "holdout": holdout,
        "domain": {"abs_log_M_over_M0_max": "0.2", "H_norm_from_holdout_center_max": "2e-5"},
        "eight_a": eight_a.str(19),
        "reference_qw": reference_qw.str(19),
        "matter_hessian_cap_coefficient": matter_hessian.str(19),
        "matter_q_cap_coefficient": matter_radial.str(19),
        "prime_three_over_two_negative_branch_log_lower_bound_value": log_competitor_ratio_lower.str(19),
        "reflection_energy_difference_cap": reflected_difference.str(19),
        "thermal_q_lower_bound_value": thermal_q_lower.str(19),
        "matter_q_upper_bound_value": matter_q_upper.str(19),
        "affine_q_upper_bound_value": affine_q_upper.str(19),
        "reflection_entropy_q_upper_bound_value": entropy_q_upper.str(19),
        "qv_lower_bound_value": qv_lower.str(19),
        "conservative_strict_qv_lower": "1e-13",
        "stationary_energy_strict_upper": "-1e-13/12",
    }
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
