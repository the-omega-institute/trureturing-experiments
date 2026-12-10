"""Replay the radial cross kernel and a bounded holomorphic slow phase."""
import cmath
import math


def midpoint_integral(function, upper, steps=30000):
    step = upper / steps
    return step * sum(function((index + 0.5) * step) for index in range(steps))


def check_overlap(kappa, height_ratio, time_offset):
    rate = (1 + height_ratio + 1j * time_offset) * kappa / 2
    diagonal_one = lambda r: math.sqrt(kappa) * math.exp(-kappa * r / 2)
    diagonal_two = lambda r: (math.sqrt(height_ratio * kappa)
        * cmath.exp(-(height_ratio + 1j * time_offset) * kappa * r / 2))
    upper = 40 / (min(1, height_ratio) * kappa)
    norm_one = midpoint_integral(lambda r: abs(diagonal_one(r)) ** 2, upper)
    norm_two = midpoint_integral(lambda r: abs(diagonal_two(r)) ** 2, upper)
    cross = midpoint_integral(lambda r: diagonal_one(r).conjugate()
                             * diagonal_two(r), upper)
    exact = 2 * math.sqrt(height_ratio) / (1 + height_ratio + 1j * time_offset)
    assert abs(norm_one - 1) < 1e-5
    assert abs(norm_two - 1) < 1e-5
    assert abs(cross - exact) < 1e-5
    multiplier = lambda r: math.sqrt(height_ratio) * cmath.exp(
        -((height_ratio - 1) + 1j * time_offset) * kappa * r / 2)
    aligned_norm = midpoint_integral(
        lambda r: abs(multiplier(r) * diagonal_one(r) - diagonal_two(r)) ** 2,
        upper)
    assert aligned_norm < 1e-20
    assert abs(1 / rate * math.sqrt(height_ratio) * kappa - exact) < 1e-14
    print("height", height_ratio, "real shift", time_offset, "cross", exact)


def check_slow_phase():
    # The frequency is log log(1/delta). The relative inner logarithm
    # can be evaluated using exp(-frequency), without forming delta.
    ratio, offset = 2, -0.75
    shift_log = cmath.log(ratio + 1j * offset)
    previous_error = float("inf")
    previous_frequency = 0
    for frequency in (1.0, 10.0, 100.0, 1000.0):
        log_ratio = cmath.log(1 - shift_log * math.exp(-frequency))
        phase_error = abs(cmath.exp(1j * log_ratio) - 1)
        assert frequency > previous_frequency
        # The phase error may round to zero at extreme heights.
        assert phase_error <= previous_error
        previous_error = phase_error
        previous_frequency = frequency
        # Exact Fourier overlap of exp(i*frequency*t) with the constant on [0,1].
        weak_overlap = abs((cmath.exp(1j * frequency) - 1) / (1j * frequency))
        assert weak_overlap <= 2 / frequency + 1e-15
        print("slow frequency", frequency, "comparable-shift error", phase_error,
              "constant-test overlap", weak_overlap)


if __name__ == "__main__":
    for height, translation in ((1, 0), (2, 0), (3, 0.5), (1, -2)):
        check_overlap(1.3, height, translation)
    check_slow_phase()
    print("Cross kernel, alignment and slow frequency checks passed.")
