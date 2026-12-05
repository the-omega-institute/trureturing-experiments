"""Numerical three-arm clock readout in a supplied static radial metric."""

from cmath import exp, phase
from math import asinh, isclose, pi, sqrt


def proper_radius(u):
    """Proper radial distance / r_s from the Schwarzschild horizon, u=r/r_s."""
    return sqrt(u*(u-1)) + asinh(sqrt(u-1))


def schwarzschild_lapse(offset):
    target = proper_radius(4) + offset
    low, high = 1.0, 8.0
    assert proper_radius(low) < target < proper_radius(high)
    for _ in range(60):
        mid = (low + high) / 2
        if proper_radius(mid) < target:
            low = mid
        else:
            high = mid
    return sqrt(1 - 1/((low + high)/2))


def prepared_ports(lapses, hold, fixed_offsets, rate_errors):
    """Balanced paths, two occupied energies. Return ports conditioned on energy."""
    result = {}
    for excited in (0, 1):
        amplitudes = []
        for i, lapse in enumerate(lapses):
            # Common-arm phases may even vary with the duration.
            common = (i+1)**2 * (0.13 + 0.003*hold)
            internal = fixed_offsets[i] + hold*(rate_errors[i] - lapse)
            amplitudes.append(exp(1j * (common + excited*internal)))
        for higher in (1, 2):
            left, right = amplitudes[higher], amplitudes[higher-1]
            result[excited, higher] = [abs(left + z*right)**2/6 for z in (1, 1j, -1, -1j)]
    return result


def read_second_phase(ports):
    def coherence(energy, bond):
        p0, p90, p180, p270 = ports[energy, bond]
        scale = p0 + p180
        assert isclose(scale, 2/3) and isclose(scale, p90 + p270)
        return complex(p0 - p180, p90 - p270) / scale

    lower = coherence(1, 1) / coherence(0, 1)
    upper = coherence(1, 2) / coherence(0, 2)
    return upper / lower


FIXED = (0.09, -0.18, 0.06)
ZERO = (0., 0., 0.)


def phase_change(lapses, holds, rate_errors=ZERO):
    # Each sampled change must already be known to have magnitude below pi.
    phases = [read_second_phase(prepared_ports(lapses, t, FIXED, rate_errors)) for t in holds]
    return sum(phase(b/a) for a, b in zip(phases, phases[1:]))


def main():
    center = sqrt(3/4)
    hold = 50.0  # omega times the coordinate hold duration
    target = -1/64  # r_s^2 R_hat0 hatl hat0 hatl at r=4 r_s
    last_error = 1.
    for h in (1/2, 1/4, 1/8, 1/16):
        offsets = (-h, 0., h)
        lapses = [schwarzschild_lapse(x) for x in offsets]
        radian = phase_change(lapses, (0., hold))
        tidal = -radian / (hold*center*h*h)
        reference = (lapses[2] - 2*lapses[1] + lapses[0]) / (center*h*h)
        assert isclose(tidal, reference, abs_tol=1e-11)
        error = abs(tidal-target)
        assert error < last_error/3.9
        last_error = error
        # Match both the central lapse and its first proper-distance derivative.
        rindler = [center + x/32 for x in offsets]
        flat = -phase_change(rindler, (0., hold)) / (hold*center*h*h)
        assert abs(flat) < 1e-11
        print(f"h/r_s={h:g}  Schwarzschild={tidal:.12f}  Rindler={flat:.12f}")

    h = 0.5
    lapses = [schwarzschild_lapse(x) for x in (-h, 0., h)]
    holds = range(0, 4001, 50)
    unwrapped = phase_change(lapses, holds)
    principal = phase_change(lapses, (0, 4000))
    true_slope = -(lapses[2] - 2*lapses[1] + lapses[0])
    assert abs(50*true_slope) < pi and abs(principal-unwrapped) > 2*pi
    assert isclose(unwrapped, 4000*true_slope, abs_tol=1e-10)
    # A shift of the excited level proportional to hold time survives subtraction.
    bias = (0., 0., 0.001)
    measured = phase_change(lapses, (0, hold), bias)
    assert isclose(measured/hold, true_slope + bias[2], abs_tol=1e-12)
    print(f"Long hold: principal={principal:.8f}, unwrapped={unwrapped:.8f} rad")
    print("Time-dependent level shift adds 0.001 to the recovered phase slope.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable numerical checks.")
    main()
