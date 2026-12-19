"""Positive weak adjoint lapse on a periodic contracting transport field."""

from math import log, pi, sin, tan

from scipy.integrate import quad


def lapse(theta, exponent):
    # b=-sin(theta), a=exponent, clock-rate density 1.
    # q=(-b)N=tan(theta/2)^(-exponent)∫_0^theta tan(s/2)^exponent ds.
    p = tan(theta/2)
    integral, _ = quad(lambda s: (tan(s/2)/p)**exponent,
                       0, theta, epsabs=1e-12, epsrel=1e-11, limit=250)
    return integral/sin(theta)


def main():
    for exponent in (0.6, 1.0, 1.5):
        integral, error = quad(lambda theta: lapse(theta, exponent),
                               0, pi, epsabs=1e-6, epsrel=1e-6, limit=200)
        assert abs(exponent*2*integral-2*pi) < 1e-4
        print(f"a/kappa={exponent:.1f}: normalized mass balance "
              f"{exponent*2*integral/(2*pi):.9f}, reported quadrature error {error:.3g}")
        for distance in (1e-2,1e-3,1e-4):
            value = lapse(pi-distance,exponent)
            normalized = (value*distance**(1-exponent) if exponent<1 else
                          value/log(1/distance) if exponent==1 else value)
            print(f"  pi-theta={distance:.0e} lapse={value:.9g} normalized={normalized:.8g}")
        if exponent > 1:
            assert abs(lapse(pi-1e-5, exponent)-1/(exponent-1)) < 0.02


if __name__ == "__main__":
    main()
