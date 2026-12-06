"""Compare incoming and outgoing subdivisions and count all tangent-model exits."""

from cmath import exp
from fractions import Fraction as Q
from math import cos, isclose, log, pi, sin


def crossing(left, below, right, radius):
    # (R-2M_left)(R-2M_right) = (R-2M_below)(R-2M_above)
    return (radius - (radius - 2*left) * (radius - 2*right) / (radius - 2*below)) / 2


def check_subdivision(radius):
    left, e1, e2, i1, i2 = Q(1, 2), Q(1, 10), Q(1, 5), Q(1, 8), Q(1, 4)
    e, inc = e1 + e2, i1 + i2
    below, right = left + e, left + e + inc
    assert radius > 2*right
    unsplit = crossing(left, below, right, radius)
    total = unsplit - left - inc
    # Incoming layers cross the outgoing shell in radial order.
    middle = crossing(left, below, below + i1, radius)
    end = crossing(middle, below + i1, right, radius)
    first = middle - left - i1
    second = end - middle - i2
    assert end == unsplit and (first, second) == (total*i1/inc, total*i2/inc)
    second_ratio = ((e-first)*i2/second) / (e*i1/first)
    gap = radius - 2*below
    assert second_ratio == (gap - 2*i1) / gap
    # One ingoing shell crosses the outer outgoing layer first.
    middle = crossing(left+e1, below, right, radius)
    end = crossing(left, left+e1, middle, radius)
    outer = middle - left - e1 - inc
    inner = end - left - inc - outer
    assert end == unsplit and (outer, inner) == (total*e2/e, total*e1/e)
    inner_ratio = (e1*(inc+outer)/inner) / (e2*inc/outer)
    assert inner_ratio == (gap + 2*e2) / gap
    return float(second_ratio), float(inner_ratio)


def band_ports(exponent, width=0.2):
    # Flat probability in log frequency. Project onto the original two modes.
    samples = 4096
    packets = []
    for center in [0, pi]:
        log_frequencies = (center + width*((j+0.5)/samples-0.5) for j in range(samples))
        packets.append(sum(exp(-1j * exponent * x) for x in log_frequencies) / samples)
    plus = abs((packets[0] + packets[1]) / 2)**2
    minus = abs((packets[0] - packets[1]) / 2)**2
    return (plus, minus, 1 - plus - minus)


def main():
    for radius in [Q(7), Q(70), Q(7000)]:
        incoming, outgoing = check_subdivision(radius)
        print(f"R={radius}, late/early stationary frequencies: incoming {incoming:.9f}, outgoing {outgoing:.9f}")
    # Stationarity of a sum of logarithmic actions at fixed total transfer t.
    c1, c2, total = 3.0, 5.0, 2.5
    t1 = total*c1/(c1+c2)
    t2 = total-t1
    assert isclose(c1/t1, c2/t2)
    constant = c1*log(c1/(c1+c2)) + c2*log(c2/(c1+c2))
    assert isclose(c1*log(t1)+c2*log(t2), (c1+c2)*log(total)+constant)
    for beta in [0, 0.5]:
        plus, minus, rest = band_ports(beta)
        x = beta*0.2/2
        attenuation = (sin(x)/x)**2 if x else 1
        analytic = (attenuation*cos(beta*pi/2)**2, attenuation*sin(beta*pi/2)**2, 1-attenuation)
        assert all(isclose(actual, expected, abs_tol=6e-11) for actual, expected in zip((plus,minus,rest), analytic))
        print(f"residual exponent {beta}: plus {plus:.9f}, minus {minus:.9f}, complement {rest:.9f}")


if __name__ == "__main__":
    main()
