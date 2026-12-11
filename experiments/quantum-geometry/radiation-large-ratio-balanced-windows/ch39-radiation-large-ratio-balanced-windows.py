"""Replay the signed-switch ordered limit and its detuning."""

import cmath
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import math
from pathlib import Path
import sys


def second_order_product(windows):
    exponent = 0j
    factors = []
    phases = []
    for diagonal, pair, parameter in windows:
        frequency = 4 * diagonal
        angle = parameter * frequency
        phase = cmath.exp(1j * angle)
        factor = (phase - 1) / frequency if frequency else 1j * parameter
        curvature = (phase - 1 - 1j * angle) / frequency**2 if frequency else -parameter**2 / 2
        factors.append(factor)
        phases.append(phase)
        exponent += 2 * abs(pair)**2 * curvature
    for left, (_, pair_left, _) in enumerate(windows):
        for right in range(left + 1, len(windows)):
            exponent += (2 * pair_left * windows[right][1].conjugate() * factors[left]
                         * factors[right] * math.prod(phases[left + 1:right]))
    return exponent


def verify_oscillators(torus_replay):
    for number in (-4.3, -1.13, 0.0, 2.17, 5.4):
        for amplitude in (0.013, 0.0065, 0.00325):
            windows = [
                (0.0, amplitude * (0.1 + 0.6j), 0.55),
                (number, amplitude * (-0.4 - 0.33j), -0.63),
                (0.0, amplitude * (0.3 + 0.5j), -0.3),
            ]
            vector = [1 + 0j] + [0j] * 4
            for diagonal, pair, parameter in reversed(windows):
                vector = torus_replay.apply_exponential(vector, diagonal, pair, parameter)
            difference = abs(cmath.log(vector[0]) - second_order_product(windows))
            assert difference < 4 * amplitude**4, (number, amplitude, difference)


def verify_labels():
    # Ordered lists of (complex balanced displacement, unbalanced label jump).
    words = [
        ([(0.4j, 0), (0j, 2), (-0.4j, 0), (0j, -2)], -0.16),
        ([(0.4j, 0), (0j, 2), (0j, -2), (-0.4j, 0)], 0),
        ([(0.4j, 0), (0j, -2), (0.3 + 0.2j, 0), (0j, 2), (-0.4j, 0)], -0.065),
        ([(0.4j, 0), (0j, 2), (0.3 + 0.2j, 0), (0j, -2), (-0.2j, 0)], -0.085),
        ([(0.4j, 0), (0j, 2), (-0.4j, 0), (0j, -1), (0j, -1)], -0.16),
        ([(0.15, 0), (0j, 4), (0j, -4), (0.21j, 0)], -0.0333 - 0.0315j),
    ]
    for word, expected in words:
        label = 0
        displacements = {}
        imaginary_exponent = 0.0
        for Weyl_shift, label_jump in word:
            earlier = displacements.get(label, 0j)
            imaginary_exponent -= (earlier.conjugate() * Weyl_shift).imag
            displacements[label] = earlier + Weyl_shift
            label += label_jump
        observed = -0.5 * sum(abs(value)**2 for value in displacements.values()) + 1j * imaginary_exponent
        assert abs(observed - expected) < 1e-13


def radial_correlation(angle, spacing):
    def weight(momentum):
        return momentum**4 * cmath.exp(-momentum**2 + 1j * angle * momentum)

    return spacing * sum(weight(index * spacing) for index in range(1, int(8 / spacing) + 1))


def verify_detuning():
    variance = 3 * math.sqrt(math.pi) / 8
    for ratio in (20, 50, 100):
        spacing = ratio**-2
        no_shift = radial_correlation(0, spacing)
        desynchronized = radial_correlation(ratio, spacing)
        boundary = radial_correlation(ratio * (0.5 / ratio), spacing)
        assert abs(no_shift - variance) < 1e-12
        assert abs(desynchronized) < 0.00002
        assert abs(boundary - radial_correlation(0.5, 1 / 4096)) < 1e-12
        assert abs(boundary - no_shift) > 0.2
    assert abs(radial_correlation(-0.5, 1 / 4096) - radial_correlation(0.5, 1 / 4096).conjugate()) < 1e-13


def main():
    source = (
        Path(sys.argv[1]) if len(sys.argv) == 2 else
        Path(__file__).resolve().parent.parent / "radiation-late-volume-transition"
    )
    assert sha256((source / "README.md").read_bytes()).hexdigest() == "73597edfddec2fecf4fafd57ef7e2d06ecd77e37d85ad1d9db0630f440e2f9b1"
    replay = source / "ch39-radiation-late-volume-transition.py"
    assert sha256(replay.read_bytes()).hexdigest() == "e1bac017df24e050923c5ea85be73526c2f9876f917cc29c3a3f8bfa5a226e1c"
    specification = spec_from_file_location("late_volume_transition", replay)
    torus_replay = module_from_spec(specification)
    specification.loader.exec_module(torus_replay)
    verify_oscillators(torus_replay)
    verify_labels()
    verify_detuning()
    print("31 signed oscillator, discrete-label and detuning fixtures passed")


if __name__ == "__main__":
    main()
