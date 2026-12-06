"""Synthetic four-fringe test for one calibrated radiative TT wavepacket."""
from cmath import exp as complex_exp
from math import acos, asin, cos, e, exp, pi, sin, sqrt

C = 299_792_458.0
G = 6.67430e-11
HBAR = 1.054571817e-34


def characteristic_one(xi, survival=1.0):
    x = abs(xi)**2
    return (1 - survival*x) * exp(-x/2)


def coherent_pair(xi, angle):
    alpha = complex_exp(1j*angle)
    return exp(-abs(xi)**2/2) * cos(2 * (xi * alpha.conjugate()).imag)


def bochner(fringe):
    a = sqrt(2)
    return 1 + fringe(a) + fringe(1j*a) + (fringe((1+1j)*a) + fringe((1-1j)*a))/2


def first_calibration():
    lo, hi = 0.0, 1.0
    for _ in range(64):
        mid = (lo+hi)/2
        if characteristic_one(mid) > 0.5:
            lo = mid
        else:
            hi = mid
    xi = (lo+hi)/2
    return xi, asin(acos(1-xi**2)/(2*xi))


def packet_scale():
    length = 4_000.0
    omega = pi*C/(2*length)
    optical = 2*pi*C/1.064e-6
    half_band, angle = 0.01, 0.01
    solid_angle = 4*pi*sin(angle/2)**2
    k = omega/C
    k_volume = solid_angle * k**3 * (2*half_band + 2*half_band**3/3)
    effective_volume = (2*pi)**3/k_volume
    h_zpf = sqrt(8*pi*G*HBAR/(C*C*omega*effective_volume))
    response = 2*length/C * sin(omega*length/C)/(omega*length/C)
    xi_one = optical * h_zpf * response
    zeta = effective_volume*k**3
    planck_time = sqrt(G*HBAR/C**5)
    assert abs(xi_one/(2*sqrt(8*pi/zeta)*optical*planck_time)-1) < 1e-12

    # Integrate differential delay directly on two null round trips.
    for x in (0.1, pi/2, pi):
        samples = 2048
        integral = sum(cos(x*((j+0.5)*2/samples-1)) for j in range(samples))/samples
        assert abs(integral - sin(x)/x) < 1e-7
    print(f"f={omega/(2*pi):.2f} Hz, V_eff={effective_volume:.5e} m^3, zeta={zeta:.5e}")
    print(f"h_zpf={h_zpf:.5e}, |xi_one|={xi_one:.5e},"
          f" path-number difference for |xi|=2: {2/xi_one:.5e}")


def main():
    xi, angle = first_calibration()
    assert abs(coherent_pair(xi, angle)-0.5) < 1e-13
    assert abs(characteristic_one(xi)-0.5) < 1e-13
    quantum = bochner(characteristic_one)
    control = bochner(lambda value: coherent_pair(value, angle))
    threshold = (e+1)/4
    assert abs(quantum-(1-2/e-3/e**2)) < 1e-14
    assert abs(bochner(lambda y: characteristic_one(y, threshold))) < 1e-13
    assert quantum < 0 < control
    print(f"matched |xi|={xi:.9f}, coherent-pair phase={angle:.9f}, both coherences=0.5")
    print(f"W(one quantum)={quantum:.9f}, W(coherent pair)={control:.9f}")
    print(f"vacuum-loss survival threshold={threshold:.9f},"
          f" uncorrected optical contrast threshold={1/(1-quantum):.9f},"
          f" uniform per-fringe error ceiling={-quantum/3:.9f}")
    packet_scale()


if __name__ == "__main__":
    main()
