"""Replay the rational inputs to the three-power Einstein-frame bound."""

from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
from runpy import run_path


PREFIX_SOURCE = "737d578ce0ba42bc04afb1a3f16765125751da43a0d2d7e82752a9de4eaa2917"
PREFIX_STDOUT = "f39ae2c889899b6f7cf703529f6f8dde59a46dc0e73ff2f5c72284257b673da3"


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def replay_prefix():
    source = Path(__file__).with_name("ch39-periodic-scalars-all-angle-radial.py")
    require(sha256(source.read_bytes()).hexdigest() == PREFIX_SOURCE, "prefix source digest")
    stdout = StringIO()
    with redirect_stdout(stdout):
        run_path(str(source), run_name="__main__")
    digest = sha256(stdout.getvalue().encode("ascii")).hexdigest()
    require(digest == PREFIX_STDOUT, "prefix replay output digest")
    finite = Fraction(54478795486, 10**11)
    late = Fraction(58787083193, 10**11)
    lower = Fraction(1, 2)
    require(min(finite, late) > lower, "all nonempty prefixes exceed the common lower bound")
    return lower, digest


def shifted_derivative(exponent, shift, terms):
    """Apply D-shift to M**exponent times a sum of s**power I_order."""
    result = defaultdict(int)
    for (power, order), coefficient in terms.items():
        result[power, order] += (exponent - shift - 2 * power) * coefficient
        result[power + 1, order + 1] += 2 * coefficient
    return {term: value for term, value in result.items() if value}


def main():
    external = internal = 4
    measure_exponent = Fraction(internal * external, external - 2)
    bulk_exponent = measure_exponent - internal
    exponents = tuple(bulk_exponent + 2 * order for order in (0, 2, 4))
    winding_exponent = external + measure_exponent
    kinetic = (
        Fraction((external - 1) * internal**2, external - 2)
        - internal * (internal - 1)
    )
    require(measure_exponent == 8 and winding_exponent == 12, "external Weyl measure")
    require(exponents == (4, 8, 12) and kinetic == 12, "EH breathing-mode normalization")

    low, ym, high = map(int, exponents)
    constant = low * high
    ym_coefficient = (ym - low) * (ym - high)
    require((constant, ym_coefficient) == (48, -16), "local elimination")
    mass_coefficients = [-3 * constant / kinetic, ym_coefficient / kinetic]
    require(mass_coefficients == [-12, Fraction(-4, 3)], "dS mass normalization")

    winding_power = int(winding_exponent)
    shifted = shifted_derivative(winding_power, high, {(0, 0): 1})
    kernel = shifted_derivative(winding_power, low, shifted)
    require(kernel == {(1, 1): 12, (2, 2): 4}, "positive-mass scalar kernel")
    # After tau = L*v and factoring s/L**3, the terms are 12*f_1 and 4*z*f_2.
    # d f_j / dz = -f_(j+1).
    first, second = kernel[1, 1], kernel[2, 2]
    psi_derivative = (second - first, -second)
    require(psi_derivative == (-8, -4), "strict decrease of the weight")

    prefix_lower, prefix_digest = replay_prefix()
    s_max = Fraction(1, 8)
    first_shell = Fraction(4, 5)
    pi_squared_upper = Fraction(22, 7) ** 2
    sqrt_five_upper = Fraction(9, 4)
    require(pi_squared_upper < 10 and s_max * first_shell * 10 == 1, "z<1")
    require(sqrt_five_upper**2 > 5, "square-root bound")
    # On 1 <= v <= 2, exp(-z*v-1/v) > 1/27 for z<1, since e<3.
    v_integral = (1 - Fraction(1, 2) ** 3) / 3
    psi_lower = first * v_integral / 27
    scalar_margin = prefix_lower * psi_lower / (16 * sqrt_five_upper * 10**3)
    require(psi_lower == Fraction(7, 54), "heat weight lower bound")
    require(scalar_margin == Fraction(7, 3888000), "normalized scalar margin per N*s")

    print(json.dumps({
        "winding_prefix_stdout_sha256": prefix_digest,
        "all_angle_prefix_lower": str(prefix_lower),
        "local_M_exponents": [low, ym, high],
        "winding_M_exponent": int(winding_exponent),
        "EH_log_radius_kinetic": int(kinetic),
        "stationary_V_coefficient": constant,
        "stationary_YM_coefficient": ym_coefficient,
        "dS_mass_coefficients": [str(value) for value in mass_coefficients],
        "scalar_kernel": {"s*I1": first, "s^2*I2": second},
        "psi_derivative": psi_derivative,
        "finite_scale_s_max": str(s_max),
        "finite_scale_normalized_margin_per_Ns": str(scalar_margin),
    }, sort_keys=True))


if __name__ == "__main__":
    main()
