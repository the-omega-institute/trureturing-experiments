"""Orbit-averaged clock-lapse damping for positive rotation and compression."""

from math import cos, exp, pi, sin, sqrt, tan

import numpy as np
from scipy.integrate import quad, solve_ivp


def rotation_lapse(theta, a):
    def rhs(angle, values):
        time, _ = values
        return (1/(2+sin(angle)), exp(-a*time))
    solution = solve_ivp(rhs, (theta,theta+2*pi), (0.0,0.0),
                         rtol=1e-10, atol=1e-12)
    time, integral = solution.y[:,-1]
    return integral/(2+sin(theta))/(1-exp(-a*time))


def contracting_lapse(distance, a):
    theta = pi-distance
    denominator = tan(theta/2)
    integral, _ = quad(lambda u: (tan(u/2)/denominator)**a,
                       0, theta, epsabs=1e-10, limit=200)
    return integral/sin(theta)


def main():
    a = 0.5
    period = 2*pi/sqrt(3)
    mean_damping = quad(lambda theta: (a-cos(theta))/(2+sin(theta)),
                        0,2*pi)[0]/period
    assert abs(mean_damping-a)<1e-10
    angles = np.arange(128)*2*pi/128
    values = np.array([rotation_lapse(float(theta),a) for theta in angles])
    assert abs(a*values.mean()-1)<1e-7
    assert values.max() < 3/a
    print(f"rotation: min instantaneous damping={a-1}, invariant mean={mean_damping:.9f}")
    print(f"  finite lapse range=[{values.min():.9f},{values.max():.9f}], "
          f"mass balance={a*values.mean():.9f}")
    print("contracting equilibrium: damping at pi=-0.5")
    for distance in (1e-2,1e-3,1e-4):
        value=contracting_lapse(distance,a)
        print(f"  distance={distance:.0e}, lapse={value:.8f}, "
              f"scaled={sqrt(distance)*value:.8f}")


if __name__ == "__main__":
    main()
