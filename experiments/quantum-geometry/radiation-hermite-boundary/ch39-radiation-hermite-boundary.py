"""Check Hermite chirp asymptotics and the actual radiation boundary normalization."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import numpy as np
from numpy.polynomial.polynomial import polyder, polyval
from scipy.integrate import quad
from scipy.special import gamma, gammaln

FROZEN_SHA = "7194a13957a226e4b41d3a3f33c48151f44142a964dca51f6fa0d298060c5975"
OUTGOING_SHA = "f447444b372934c5bee0559efe6f804e1ad8e0b1d725d3d6b33768e594e059c0"


def chirp_asymptotic(parity, y, mu):
    a = 0.75+parity/2-0.5j*mu
    h = parity+0.5
    b0 = (1-1j*y)/2
    rho0 = (1-b0)/b0
    decay = 4/(1+y*y)
    coefficient = b0**(-h)*decay**(-a)
    assert np.isclose(abs(coefficient)**2, (1+y*y)/4)
    return a, h, b0, rho0, decay, coefficient


def normalized_integral(k, parity, y, mu):
    # Exact coefficient divided by rho0^k k^(-1+i mu/2) C.
    a, h, b0, rho0, decay, _ = chirp_asymptotic(parity, y, mu)

    def integrand(x):
        s = x/k
        b = b0+s
        rho = (1-b)/b
        return (x**(a-1)*np.exp(-s)*(b0/b)**h
                * (rho/rho0)**k)

    def integrate(component):
        return sum(quad(lambda x: component(integrand(x)), low, high,
                        epsabs=1e-10, epsrel=1e-10, limit=250)[0]
                   for low, high in ((0, 10), (10, 100), (100, np.inf)))

    ratio = np.exp((gammaln(k+h)-gammaln(k+1)-(h-1)*np.log(k))/2)
    integral = integrate(np.real)+1j*integrate(np.imag)
    return ratio*decay**a/gamma(a)*integral


def chirp_checks():
    for parity in (0, 1):
        for y, mu in ((0.0, 0.0), (0.75, 1.2), (-2.0, -0.7)):
            errors = [abs(normalized_integral(k, parity, y, mu)-1)
                      for k in (128, 256, 512, 1024)]
            assert errors[-1] < 0.02
            assert errors[-1] < 0.3*errors[-3]
            print(f"parity={parity}, y={y:g}, mu={mu:g}: normalized chirp "
                  f"errors {[round(e, 8) for e in errors]}")


def actual_phase_checks(frozen, outgoing):
    rows, omega = frozen["ROWS"], frozen["OMEGA"]
    c_time, tc = outgoing["C"], outgoing["TC"]
    coefficients = outgoing["coefficients"]
    roots_and_slopes = outgoing["roots_and_slopes"]
    shifts = frozen["SHIFTS"]
    for physical_t in (0.3317, 0.332):
        t = np.expm1(c_time*(physical_t-tc))/c_time
        scale = 1/(1+c_time*t)
        quartic, quadratic, _ = coefficients(t, rows, omega)
        roots, velocities, py_values = roots_and_slopes(t, rows, omega)
        # Independent extraction from the actual normal-ordered five Wick bands.
        normal = scale*frozen["wick_coefficients"](physical_t)
        alpha = 4*normal
        for parity in (0, 1):
            j = np.arange(5)
            beta = 2*normal*(2*parity+5-4*j+j*j/2)
            beta[2] += 2*scale*omega
            for y, ydot, py in zip(roots, velocities, py_values):
                rho = (1+1j*y)/(1-1j*y)
                leading = sum(alpha*rho**shifts)
                ptheta = (1j*sum(shifts*alpha*rho**shifts)).real
                subleading = sum(beta*rho**shifts).real
                p2 = polyval(y, quadratic).real
                assert abs(leading) < 1e-9
                assert np.isclose(ptheta, 8*py/(1+y*y), rtol=1e-9)
                assert np.isclose(py, polyval(y, polyder(quartic)).real)
                assert np.isclose(subleading, 4*p2/(1+y*y), rtol=1e-9)
                theta_dot = 2*ydot/(1+y*y)
                occupation_exponent = -(subleading+theta_dot)/ptheta
                configuration_exponent = -(p2+ydot/2)/py
                assert np.isclose(occupation_exponent, configuration_exponent/2,
                                  rtol=1e-9)
                coefficient = chirp_asymptotic(
                    parity, y, configuration_exponent)[-1]
                assert np.isclose(ptheta*abs(coefficient)**2, 2*py, rtol=1e-9)
                print(f"t={physical_t:.5f}, parity={parity}, y={y:.7f}: "
                      f"nu={occupation_exponent:.8g}, "
                      f"p_theta |C|^2={ptheta*abs(coefficient)**2:.8g}, "
                      f"2 p_y={2*py:.8g}")


def main():
    sibling = Path(__file__).resolve().parent.parent
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", type=Path, default=sibling/
        "radiation-frozen-resolvent-average/ch39-radiation-frozen-resolvent-average.py")
    parser.add_argument("--outgoing", type=Path, default=sibling/
        "radiation-outgoing-evolution/ch39-radiation-outgoing-evolution.py")
    args = parser.parse_args()
    assert sha256(args.frozen.read_bytes()).hexdigest() == FROZEN_SHA
    assert sha256(args.outgoing.read_bytes()).hexdigest() == OUTGOING_SHA
    chirp_checks()
    actual_phase_checks(run_path(str(args.frozen)), run_path(str(args.outgoing)))
    print("Hermite chirp, parity phases, and actual radiation flux factors passed")


if __name__ == "__main__":
    main()
