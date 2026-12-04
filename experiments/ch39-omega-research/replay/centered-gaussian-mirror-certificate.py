"""Enclose the full positive-spectrum Gaussian squared mirror contrast."""

from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


def gaussian(x):
    return (-(x**2) / 128).exp()


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def report(name, ball, low, high):
    require(arb(low) < ball < arb(high), f"{name} enclosure failed: {ball}")
    print(f"{name} in ({low}, {high})")


def normalization():
    pi = arb.pi()
    quarter = acb(1) / 4
    half_i = acb(0, 1) / 2
    log_pi = pi.log()

    def integrand(x, _analytic):
        # The average is meromorphic. Acb returns a non-finite ball at a pole.
        psi = ((quarter + half_i * x).digamma() + (quarter - half_i * x).digamma()) / 2
        return gaussian(x) * (psi - log_pi)

    gamma_integral = sum(acb.integral(integrand, a, a + 4) for a in range(0, 64, 4)).real / pi
    gamma_tail = 74 * arb(-32).exp() / pi
    log_two = arb(2).log()
    prime_factor = 2 * (32 / pi).sqrt()
    prime_two = prime_factor * log_two / arb(2).sqrt() * (-32 * log_two**2).exp()
    require(32 * arb(3).log() > 35 and prime_factor < 7, "Prime tail comparison")
    exponent = arb(69) / 2
    prime_tail = 7 * (arb(3)**(-exponent) + arb(3)**(1 - exponent) / (exponent - 1))
    require(prime_tail < arb("2.65e-16"), "Prime tail bound")

    print("Gamma integral / pi on [0,64]:", gamma_integral)
    print("Prime term at n=2:", prime_two)
    # The omitted gamma integral may have either sign. The prime tail is nonnegative.
    gamma = gamma_integral + arb(0, gamma_tail.upper())
    prime = prime_two + arb(0).union(prime_tail.upper())
    return (2 * (arb(1) / 512).exp() + gamma - prime) / 2


def calibration_error(boxes):
    (low1, high1), (low2, high2) = boxes
    radius = arb(max(high1 - low1, high2 - low2) / 2)
    d_min = arb("3.44")
    require(arb((low2 - high1) / 2) > d_min, "Half-spacing lower bound")
    require(arb((high1 + high2) / 2) < 18, "Midpoint upper bound")
    require(arb("0.75").atan() < arb("0.65") and arb(247).sqrt() + 18 < 34,
            "Phase estimate constants")
    error = 6 * arb("0.65") * (34 / d_min**2 + 1 / d_min) * radius
    require(error < arb("3.71e-8"), "Calibration error bound")
    print("Calibration error bound:", error)
    return error


def synthetic_contrast():
    # The three unordered pairs of centered phases -delta, delta, 3 delta.
    w1, w2, w3 = (n * gaussian(arb(height)) for height, n in ((1, 1), (3, 8), (5, 8)))
    core = w1 * w2 * 144 / 125
    other_pairs = (w1 * w3 * 451584 - w2 * w3 * 531216) / 1953125
    return 2 * (core + other_pairs) / (w1 + w2 + w3)**2


def main():
    ctx.prec = 128
    calibration = run_path(str(Path(__file__).with_name("first-two-ordinates-prime-certificate.py")))
    rational = calibration["rational"]
    boxes = [tuple(map(rational, endpoints)) for endpoints in calibration["BOXES"]]

    mass = normalization()
    report("Z", mass, "0.2501138587677005", "0.2501138587679992")
    p, q = (gaussian(arb(low)).union(gaussian(arb(high))) / mass for low, high in boxes)
    tail = 1 - p - q
    report("r", tail, "0.03396129979", "0.03396130116")
    core = 288 * p * q / 125
    error = 4 * tail - 2 * tail**2
    lower, upper = core - error, core + error
    require(arb("0.11131724549") < lower and upper < arb("0.37839417604"),
            "Contrast endpoint bounds")
    report("Delta", lower.union(upper), "0.11130", "0.37842")
    phase_error = calibration_error(boxes)
    report("Delta with box-center calibration",
           (lower - phase_error).union(upper + phase_error), "0.11130", "0.37842")
    report("Synthetic Delta", synthetic_contrast(), "-0.029335", "-0.029334")


if __name__ == "__main__":
    main()
