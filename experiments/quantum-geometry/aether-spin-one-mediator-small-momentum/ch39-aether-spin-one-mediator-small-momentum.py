from math import pi, sqrt
from pathlib import Path
from runpy import run_path


cutoff_path = Path(__file__).resolve().parents[1] / "aether-spin-one-cutoff"
cutoff = run_path(str(cutoff_path / "ch39-aether-spin-one-cutoff.py"))
modes = cutoff["modes"]
root = cutoff["root"]
wave_normalization = sqrt(cutoff["C14"])


def cut_matrix(omega, momentum, first, second, cells=320):
    values = [0.0, 0.0, 0.0]
    for index in range(1, cells):
        cosine = -1 + 2 * index / cells

        def pair(radius):
            partner_sq = radius**2 + momentum**2 - 2 * radius * momentum * cosine
            return modes(radius**2)[first], modes(partner_sq)[second]

        def residual(radius):
            return sum(mode[0] for mode in pair(radius)) - omega

        radius = root(residual, 0, 2 * omega)
        (energy_p, gradient_p, state_p), (energy_q, gradient_q, state_q) = pair(radius)
        jacobian = gradient_p * radius / energy_p
        jacobian += gradient_q * (radius - momentum * cosine) / energy_q
        overlaps = [vp * vq for vp, vq in zip(state_p, state_q)]
        # The shift source has gradient matrix −I and the canonical wave has (I−C)/sqrt(c14).
        wave = (0.75 * overlaps[0] + 0.25 * overlaps[1]) / wave_normalization
        shift = -sum(overlaps)
        measure = radius**4 * (1 - cosine**2) / (energy_p * energy_q * jacobian)
        measure *= (energy_p - energy_q)**2
        simpson_weight = 4 if index % 2 else 2
        for column, source in enumerate((wave**2, wave * shift, shift**2)):
            values[column] += simpson_weight * measure * source
    phase = (0.5 if first == second else 1) / (16 * pi)
    return tuple(value * phase * 2 / (3 * cells) for value in values)


def main():
    omega = 3.0
    rest_aa = 13 * sqrt(13) / (9216 * pi)
    light_offset = (-2 + sqrt(109)) / 3
    light_radius = sqrt(light_offset + 13 / 16)
    light_energy, light_gradient, _ = modes(light_radius**2)[0]
    assert abs(light_energy - omega / 2) < 1e-14
    light_derivative = light_radius * light_gradient / light_energy
    diagonal_shift_target = light_radius**4 * light_derivative / (240 * pi * light_energy**2)
    assert diagonal_shift_target > 0

    errors = []
    for momentum in (0.08, 0.04, 0.02, 0.01):
        light = cut_matrix(omega, momentum, 0, 0)
        mixed = cut_matrix(omega, momentum, 1, 0)
        aa, ab, bb = [a + b for a, b in zip(light, mixed)]
        schur = aa - ab**2 / bb
        assert bb > 0 and schur > rest_aa / 2
        errors.append(abs(schur - rest_aa))
        print(
            f"K={momentum:.3f}: Schur={schur:.9e}, "
            f"AB/K²={ab / momentum**2:.9e}, LL_BB/K²={light[2] / momentum**2:.9e}"
        )
    assert all(later < earlier for earlier, later in zip(errors, errors[1:]))
    assert errors[-1] < rest_aa * 1e-3
    assert abs(light[2] / momentum**2 - diagonal_shift_target) < diagonal_shift_target * 1e-3
    print(f"Rest Schur={rest_aa:.9e}, limiting LL shift pivot={diagonal_shift_target:.9e}")


if __name__ == "__main__":
    main()
