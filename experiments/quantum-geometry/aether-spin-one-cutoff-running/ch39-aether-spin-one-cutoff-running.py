from math import exp, log, log1p, pi, sqrt


MOMENTUM = 2.0
GAMMA = 1000.0
SPEEDS = (0.5, sqrt(3) / 2)
FREE_INVERSE = MOMENTUM**2 / 2
SHIFT_STIFFNESS = -MOMENTUM**2 / 2


def cutoff_matrices(logarithm, frequency_squared):
    cutoff_squared = exp(2 * logarithm)
    static = [0.0] * 3
    difference = [0.0] * 3
    for speed in SPEEDS:
        threshold_squared = (speed * MOMENTUM)**2
        wave_source = sqrt(2) * (1 - speed**2)
        base_log = 2 * logarithm - log(threshold_squared)
        delta_log = log1p(-frequency_squared / cutoff_squared)
        delta_log -= log1p(-frequency_squared / threshold_squared)
        base = cutoff_squared - threshold_squared - threshold_squared * base_log
        delta = frequency_squared * base_log + (frequency_squared - threshold_squared) * delta_log
        prefactor = MOMENTUM**2 / (1920 * pi**2 * speed**3)
        for i, component in enumerate((wave_source**2, -wave_source, 1)):
            static[i] += prefactor * component * base
            difference[i] += prefactor * component * delta
    return static, difference


def statically_tuned_inverse(logarithm, frequency_squared):
    coupling = GAMMA / logarithm
    (_, mixing, shift), (delta_aa, delta_ab, delta_bb) = cutoff_matrices(
        logarithm, frequency_squared
    )
    d_bb = SHIFT_STIFFNESS - coupling * shift
    d_ab = -coupling * mixing
    tilt = -d_ab / d_bb
    change_aa = -frequency_squared - coupling * delta_aa
    change_ab = -coupling * delta_ab
    change_bb = -coupling * delta_bb
    residual = change_ab + tilt * change_bb
    inverse = FREE_INVERSE + change_aa + 2 * tilt * change_ab + tilt**2 * change_bb
    return inverse - residual**2 / (d_bb + change_bb)


def main():
    length_squared = GAMMA / (240 * pi**2 * (1 + 3 * sqrt(3)))
    errors = []
    for logarithm in (10, 20, 40, 80, 160):
        assert statically_tuned_inverse(logarithm, 0) == FREE_INVERSE
        error = 0.0
        for x in (0.25, 1.0, 2.0):
            expected = FREE_INVERSE + x * (1 + length_squared * MOMENTUM**2)
            value = statically_tuned_inverse(logarithm, -x)
            error = max(error, abs(value - expected))
        errors.append(error)
        print(f"log cutoff={logarithm:3d}, maximum Euclidean error={error:.8g}")
    assert all(later < earlier for earlier, later in zip(errors, errors[1:]))
    assert errors[-1] < 5e-3

    # At nonzero radius the trace of the derivative is -2 Y_ell / ell².
    length = sqrt(length_squared)
    radius = 2 * length
    yukawa = exp(-radius / length) / (4 * pi * length_squared * radius)
    trace = -2 * yukawa / length_squared
    assert trace < 0
    print("Noncontact vorticity trace at two screening lengths:", trace)


if __name__ == "__main__":
    main()
