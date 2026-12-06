"""Ramsey visibility cost for closing a target line in an illustrative thermal band."""
from cmath import exp as complex_exp
from math import exp, fsum, pi, sin, sqrt

from closed_force import trajectory


SHAPES = ((1, 1, 1, 1), (1, -1, 1, -1))
PANELS = 8192


def fourier_response(word, frequency):
    """Integrate exp(i*frequency*s) over each equal-duration pulse segment."""
    width = 1 / len(word)
    amplitude = width if frequency == 0 else 2 * sin(frequency * width / 2) / frequency
    return amplitude * sum(value * complex_exp(1j * frequency * (j + .5) * width)
                           for j, value in enumerate(word))


def main():
    target_frequency = 2 * pi
    phase_entries = []
    gram_entries = []
    for word in SHAPES:
        endpoint, areas = trajectory(word, target_frequency)
        assert max(map(abs, endpoint)) < 1e-14
        assert abs(fourier_response(word, target_frequency)) < 1e-14
        phase_entries.append(fsum(value * area for value, area in zip(word, areas)))
        # The half in the thermal characteristic function and dμ=dν/π make
        # the diagonal entry exactly the band average of |Y|².
        gram_entries.append(fsum(abs(fourier_response(word, pi + (j + .5) * 2*pi / PANELS))**2
                                 for j in range(PANELS)) / PANELS)
    expected_phase = (1 / (4*pi*pi), (1 - 4/pi) / (4*pi*pi))
    assert max(abs(x-y) for x, y in zip(phase_entries, expected_phase)) < 1e-14
    _, odd_areas = trajectory(SHAPES[1], target_frequency)
    assert abs(sum(odd_areas)) < 1e-14
    assert abs(abs(fourier_response(SHAPES[0], pi)) - 2/pi) < 1e-14

    gram_error = (7/6) * (2*pi/PANELS)**2 / 24
    ratios = [abs(h)/g for h, g in zip(phase_entries, gram_entries)]
    upper_ratios = [abs(h)/(g-gram_error) for h, g in zip(phase_entries, gram_entries)]
    phase_target = .01
    loss_floor = 2*phase_target/max(upper_ratios)
    scale = sqrt(phase_target/phase_entries[0])
    attainable_loss = 2*scale**2*gram_entries[0]
    assert 0 < scale < 1 and ratios[0] > ratios[1]
    assert .06213 < loss_floor <= attainable_loss
    print(f"Closed target-mode phase matrix diagonal: {phase_entries}")
    print(f"Thermal-band Gram diagonal: {gram_entries}, quadrature error <= {gram_error:.3g}")
    print(f"Unit constant pulse single-clock visibility: {exp(-gram_entries[0]):.8f}")
    print(f"Target {phase_target} rad, loss sum >= {loss_floor:.8f}, "
          f"visibility product <= {exp(-loss_floor):.8f}")
    print(f"Equal constant pulses with amplitude {scale:.8f} give loss sum {attainable_loss:.8f}")


if __name__ == "__main__":
    main()
