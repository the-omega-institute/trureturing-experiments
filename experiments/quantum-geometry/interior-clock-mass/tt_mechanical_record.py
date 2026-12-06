"""Mechanical quadrupole damping and the path record of a closed drive."""

from cmath import exp as cexp
from math import exp, expm1, factorial, fsum, pi, sin, sqrt

from tt_conserved_emitter import C, G, HBAR, OMEGA, RADIUS, WIDTH, midpoint, spectral_moment


def replay_pulse(nbins):
    # Vacuum beam splitters realize local dissipative increments. Apply a
    # displacement after each step to follow a pulse with zero endpoints.
    grav, material = 0.12, 0.73
    dt = 1.0/nbins
    survival = exp(-(grav+material)*dt/2)
    emitted_fraction = -expm1(-(grav+material)*dt)
    amplitudes = [0j, 0j]
    counts = [0.0, 0.0]
    log_overlap = 0.0
    for i in range(nbins):
        old = sin(pi*i*dt)**2
        next_value = sin(pi*(i+1)*dt)**2
        for port, rate in enumerate((grav, material)):
            fraction = emitted_fraction * rate/(grav+material)
            counts[port] += fraction * abs(amplitudes[0])**2
            if port == 1:
                log_overlap -= fraction * abs(amplitudes[0]-amplitudes[1])**2/2
        for branch, rot in enumerate((1, cexp(2j*pi/3))):
            drive = rot * (next_value - survival*old)
            amplitudes[branch] = survival*amplitudes[branch] + drive
    assert max(map(abs, amplitudes)) < 2e-15
    assert abs(counts[1]/counts[0] - material/grav) < 1e-12
    assert abs(log_overlap + 1.5*counts[1]) < 1e-13
    assert abs(counts[0] - grav*3/8) < 0.02/nbins
    return counts[0]


def erase_record(mean):
    phase = cexp(2j*pi/3)
    weights = [fsum(exp(-mean)*mean**n/factorial(n) for n in range(k, 90, 3))
               for k in range(3)]
    bare = sum(weight*phase**k for k, weight in enumerate(weights))
    corrected = sum(weight*phase**k*phase**(-k) for k, weight in enumerate(weights))
    assert abs(bare - cexp(mean*(phase-1))) < 1e-14
    assert abs(corrected - 1) < 1e-14


def harmonic_integral(power, omega, duration):
    def density(x):
        return (omega+x/duration)**power*exp(-x*x)
    return duration*midpoint(density, -12, 12, 960)


def main():
    m = 1000.0
    gradient = sqrt(2)*m*RADIUS
    zpf = sqrt(HBAR/(2*m*OMEGA))
    grav_rate = 2*G*(gradient*zpf)**2*OMEGA**5/(5*HBAR*C**5)
    quadrupole = sqrt(HBAR/spectral_moment(5, 960))
    excursion = quadrupole/gradient
    peak_energy = m*(OMEGA*excursion)**2/2
    occupation_time = (excursion/(2*zpf))**2 * WIDTH*sqrt(pi)
    markov_count = grav_rate*occupation_time
    assert abs(markov_count-1) < 1.5e-5

    # Compare fundamental and twice-carrier positive-frequency spectra;
    # the latter has the narrower temporal envelope exp(-t²/T²).
    ratio = (excursion/(4*sqrt(3)*RADIUS))**2
    second_count = ratio * harmonic_integral(5, 2*OMEGA, WIDTH/sqrt(2))
    second_count /= harmonic_integral(5, OMEGA, WIDTH)
    narrowband = 2/(3*sqrt(2))*(excursion/RADIUS)**2
    assert abs(second_count/narrowband-1) < 1e-5

    coarse, fine = (replay_pulse(n) for n in (200, 800))
    assert abs(fine-0.045) < abs(coarse-0.045)
    for mean in (0.02, 0.7, 6.0):
        erase_record(mean)
    quality_ratio = OMEGA/grav_rate
    print(f"peak excursion={excursion:.10g} m, energy={peak_energy:.9g} J")
    print(f"gravitational energy damping={grav_rate:.10g}/s, RWA packet count={markov_count:.10g}")
    print(f"second-harmonic quanta per fundamental={second_count:.9g}")
    print(f"one-graviton full collection e^-1 target: material Q >= {1.5*quality_ratio:.9g}")
    print(f"at Q=1e9: missed material fraction <= {2e9/(3*quality_ratio):.9g}")


if __name__ == "__main__":
    main()
