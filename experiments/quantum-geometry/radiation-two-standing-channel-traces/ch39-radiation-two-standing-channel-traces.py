"""Check the actual two moving reference roots and both shifted Green signs."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from io import StringIO
from pathlib import Path
from runpy import run_path

import mpmath as mp

PINS = {
    "two": "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f",
    "channels": "a4358004e9554ea772968b6143525700cc2a868d3f4c9dcf77741d023c842987",
    "moving": "d80764c66f4bf8b67fa242f63834fd0c13c0f2868fa03cfd803464cff729a0f1",
}


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    for label, name in (
        ("two", "radiation-two-standing-drift"),
        ("channels", "radiation-two-standing-quantum-channels"),
        ("moving", "radiation-two-standing-moving-loss"),
    ):
        parser.add_argument("--" + label, type=Path,
                            default=sibling / name / ("ch39-" + name + ".py"))
    modules = {}
    for label, path in vars(parser.parse_args()).items():
        assert sha256(path.read_bytes()).hexdigest() == PINS[label]
        modules[label] = run_path(str(path))
    two = modules["two"]
    channels = modules["channels"]
    moving = modules["moving"]

    mp.mp.dps = 85
    reading = Fraction("0.02746")
    polynomial = moving["fixed_chart"](channels, two, reading)
    X = channels["real"](reading)
    with redirect_stdout(StringIO()):
        table = two["tables"]()
    pure = [(powers[3], powers[4], channels["real"](value))
            for powers, value in table.items()
            if powers[0] + powers[1] == 0]

    def quartic(r, x):
        return sum(value * r**j * x**k for j, k, value in pure)

    def slope(t, bracket):
        root = mp.findroot(lambda r: quartic(r, t*t), bracket)
        b = 1 / ((2 / mp.sqrt(3)) * t)
        return (2 * root + 3) * b / (root + 3)

    t = mp.sqrt(X)
    cases = (
        ("outgoing", (mp.mpf("1.3494"), mp.mpf("1.3495")), -1),
        ("incoming", (mp.mpf("1.3642"), mp.mpf("1.3643")), 1),
    )
    for label, bracket, shift_sign in cases:
        y = slope(t, bracket)
        y_prime = mp.diff(lambda a: slope(a, bracket), t)
        g = channels["pure_derivative"](polynomial, y)
        assert abs(channels["pure_slope"](polynomial, y)) < mp.mpf("1e-60")
        assert shift_sign * y_prime > 0
        assert -shift_sign * g > 0
        # At the reparameterization reference t=t_* its first derivative
        # equals one. Both physical slope continuations give Gaussian damping.
        for delta_string in ("1e-7", "1e-8", "1e-9"):
            delta = mp.mpf(delta_string)
            # Holomorphic shift of the original reading verifies the sign
            # and the first-order slope derivative. The regular increasing
            # analytic reparameterization has the same first-order term.
            shifted_slope = slope(t + shift_sign * mp.j * delta, bracket)
            im_ratio = shifted_slope.imag / delta
            assert im_ratio > 0
            assert abs(im_ratio - shift_sign * y_prime) < (
                mp.mpf("0.0001") * abs(y_prime))
        print(label, "physical slope", mp.nstr(y, 15),
              "Green flux", mp.nstr(g, 15),
              "damping slope speed", mp.nstr(shift_sign * y_prime, 15))

        tail, beta = channels["diagonalized_tail"](polynomial, y)
        tail[(0, 0, 2, 0)] += y_prime / 2
        for channel in (0, 1, 4, 9):
            for end in (-1, 1):
                channels["check_channel"](tail, beta, g, channel, end)

    # Exact Green-form normalization on a finite mixed channel span. The
    # complex coefficient belongs to the second argument of the pairing.
    g = Fraction(7, 3)
    amplitudes = ((Fraction(2), Fraction(1, 2)),
                  (Fraction(-3, 2), Fraction(4, 3)))
    # B_j = -i*g*a_j. Compute its real and imaginary coordinates separately.
    traces = [(g * imaginary, -g * real)
              for real, imaginary in amplitudes]
    trace_flux = sum((real**2 + imaginary**2) / g
                     for real, imaginary in traces)
    expected_flux = g * sum(real**2 + imaginary**2
                            for real, imaginary in amplitudes)
    assert trace_flux == expected_flux
    print("Both moving reference shifts and polarized flux normalization passed.")


if __name__ == "__main__":
    main()
