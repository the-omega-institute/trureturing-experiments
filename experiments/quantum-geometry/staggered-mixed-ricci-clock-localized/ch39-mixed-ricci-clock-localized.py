"""Exact Fourier coefficients for the packet's leading weak-background Hessian."""

from fractions import Fraction as F


def multiply(left, right):
    result = {}
    for i, a in left.items():
        for j, b in right.items():
            mode = i + j
            result[mode] = result.get(mode, F(0)) + a * b
    return result


def main():
    # Shift the coordinate by pi/2 so the heavy background gradient
    # at leading order is -epsilon cos(y).
    gradient_per_amplitude = {-1: F(-1, 2), 1: F(-1, 2)}
    envelope = {-1: F(1, 4), 0: F(1), 1: F(1, 4)}
    envelope_norm = multiply(envelope, envelope)[0]
    assert envelope_norm == F(9, 8)

    for wave_number in (8, 16, 32, 64, 128):
        cosine = {-wave_number: F(1, 2), wave_number: F(1, 2)}
        # i*sin(ny) has rational coefficients. The negative sine packet
        # is i times this array, so its derivative multiplies mode m by -m.
        i_sine = {-wave_number: F(-1, 2), wave_number: F(1, 2)}
        trace = multiply(envelope, cosine)
        i_sine_packet = multiply(envelope, i_sine)
        trace_second = {m: -m**2 * value for m, value in trace.items()}
        matter_first = {m: -m * value for m, value in i_sine_packet.items()}
        leading_hessian = 4 * multiply(multiply(gradient_per_amplitude, trace_second), matter_first)[0]
        quotient = leading_hessian / envelope_norm
        assert leading_hessian == -wave_number**3 - F(wave_number, 2)
        assert quotient == -F(8, 9) * wave_number**3 - F(4, 9) * wave_number
        print(f"n={wave_number:3}: leading weak-background Rayleigh coefficient = {quotient}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
