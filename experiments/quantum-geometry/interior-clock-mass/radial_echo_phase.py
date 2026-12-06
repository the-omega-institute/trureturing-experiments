"""Cross a moving spherical shell and integrate four optical phase readouts."""

from cmath import exp as cexp, phase
from math import cos, cosh, exp, fsum, isclose, log, pi, sin, sqrt
from pathlib import Path
from runpy import run_path

from sudden_ramsey import ROOTS, shell_scale

static_echo = run_path(str(Path(__file__).resolve().parents[1]
                           / "redshift-attribution" / "replay.py"))["round_trip"]
DETECTOR = 8
K = float(ROOTS[3])
R = 2/(1-K*K)
DR = 4*K/(1-K*K)**2
RED = sqrt(1 - 2/DETECTOR)


def tortoise(r):
    return r + 2*log(r/2-1)


def response(freq):
    angle = freq*R/K
    sinc = sin(angle)/angle if angle else 1
    return 2*RED*DR*((1/K-1/K**2)*cos(angle) - sinc/(K**3*R))


def root(fn, low, high):
    assert fn(low) <= 0 <= fn(high)
    for _ in range(55):
        mid = (low + high)/2
        if fn(mid) > 0:
            high = mid
        else:
            low = mid
    return (low + high)/2


def exact_echo(amplitude, freq, offset):
    # A prescribed test trajectory in exterior Schwarzschild time, launch at zero.
    def radius(t):
        return R + DR*amplitude*cos(freq*t+offset)

    def interior_rate(t):
        f = 1-2/radius(t)
        velocity = -DR*amplitude*freq*sin(freq*t+offset)
        return sqrt(f + (1-1/f)*velocity**2)

    t1 = root(lambda t: t + tortoise(radius(t))-tortoise(DETECTOR), 0, 20)

    def outgoing(t):
        # Composite midpoint integration of interior time from entry to exit.
        step = (t-t1)/256
        elapsed = step*fsum(interior_rate(t1+(j+0.5)*step) for j in range(256))
        return elapsed - radius(t1) - radius(t)

    t2 = root(outgoing, t1, t1+30)
    return RED*(t2+tortoise(DETECTOR)-tortoise(radius(t2)))


def position_density(y, angle, kind):
    amplitude = 0.5
    center = 2*amplitude*cos(angle)
    gaussian = exp(-y*y/2)/sqrt(2*pi)
    if kind == "vacuum":
        return gaussian
    mixture = gaussian*exp(-center*center/2)*cosh(center*y)
    if kind == "mixture":
        return mixture
    interference = gaussian*exp(-center*center/2)*cos(2*amplitude*sin(angle)*y)
    return (mixture-interference)/(1-exp(-2*amplitude**2))


def optical_visibility(xi, kind, width, omega, steps):
    angle = phase(xi)+pi/2
    carrier = abs(xi)/(abs(response(omega))*width)
    spacing = 22/steps
    center_delay = static_echo(K)
    visibility = 0j
    normalization = 0.0
    for i in range(steps):
        y = -11 + (i+0.5)*spacing
        prob = position_density(y, angle, kind)*spacing
        delay = static_echo(K + width*y) - center_delay
        visibility += prob*cexp(1j*carrier*delay)
        normalization += prob
    assert abs(normalization-1) < 1e-12
    return visibility


def main():
    midpoint = tortoise(DETECTOR)-tortoise(R)+R/K
    for freq in (0, 0.2, 0.55):
        # The latter two rates test retardation on the light-travel timescale.
        amplitude, offset = 1e-5, 0.37
        derivative = (exact_echo(amplitude, freq, offset)
                      - exact_echo(-amplitude, freq, offset))/(2*amplitude)
        target = response(freq)*cos(freq*midpoint+offset)
        assert abs(derivative-target) < 4e-5, (freq, derivative, target)
        print(f"radial frequency {freq:g}: ray derivative={derivative:.8f}, formula={target:.8f}")

    _, inertia, omega = shell_scale(ROOTS[3])
    width = sqrt(1e-19/(2*inertia*omega))
    d = sqrt(3)
    probes = (d, 1j*d, (1+1j)*d, (1-1j)*d)
    for kind in ("vacuum", "mixture", "odd"):
        echoes = [optical_visibility(xi, kind, width, omega, 2048) for xi in probes]
        coarse = [optical_visibility(xi, kind, width, omega, 1024) for xi in probes]
        assert max(abs(x-y) for x, y in zip(echoes, coarse)) < 2e-9
        score = 1+echoes[0].real+echoes[1].real+(echoes[2].real+echoes[3].real)/2
        if kind == "odd":
            assert isclose(score, -0.1143982506, abs_tol=2e-8)
        else:
            assert score > 0
        print(f"{kind}: four-echo score={score:.10f}")
    print(f"delay={static_echo(K):.8f}, slope={response(omega):.8f}, "
          f"carrier range={d/(abs(response(omega))*width):.3f}"
          f"..{sqrt(2)*d/(abs(response(omega))*width):.3f}")


if __name__ == "__main__":
    main()
