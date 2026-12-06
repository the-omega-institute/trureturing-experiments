"""Replay the conserved quadrupole's energy, packet norm and cone loss."""

from cmath import exp as cexp
from math import comb, cos, e, erfc, exp, fsum, log, pi, sin, sqrt

C = 299_792_458.0
G = 6.67430e-11
HBAR = 1.054571817e-34
OMEGA = 2*pi*18_740
WIDTH = 600/OMEGA
RADIUS = 0.1


def midpoint(func, lo, hi, bins):
    step = (hi-lo)/bins
    return step*fsum(func(lo+(j+0.5)*step) for j in range(bins))


def spectral_moment(power, bins):
    def density(x):
        w = OMEGA + x/WIDTH
        return w**power * exp(-x*x - (w*RADIUS/C)**2)
    # Positive carrier at unit quadrupole. The text bounds the omitted counter-rotating lobe.
    integral = midpoint(density, -12, 12, bins)
    return G*WIDTH*integral/(10*C**5)


def time_domain_energy(quadrupole, bins):
    # The Gaussian spatial form factor smooths the far-zone waveform in time.
    rt = RADIUS/C
    duration = sqrt(WIDTH**2 + rt**2)
    frequency = OMEGA * (WIDTH/duration)**2
    amplitude = quadrupole*(WIDTH/duration)*exp(-(OMEGA*rt*WIDTH/duration)**2/2)
    def power(t):
        z = -t/duration**2 + 1j*frequency
        jerk = amplitude * exp(-(t/duration)**2/2) * (cexp(1j*frequency*t)
                 * (z**3-3*z/duration**2)).real
        return G*jerk**2/(5*C**5)
    return midpoint(power, -10*duration, 10*duration, bins)


def tail_moments(edge):
    tail = [sqrt(pi)*erfc(edge)/2, exp(-edge**2)/2]
    for k in range(2, 6):
        tail.append((edge**(k-1)*exp(-edge**2)+(k-1)*tail[k-2])/2)
    return tail


def angular_power(mu, phi):
    # Unit STF polarization diag(1,-1,0)/sqrt(2) projected onto both TT states.
    return 2*mu**2 + (1-mu**2)**2*cos(2*phi)**2/2


def angular_integral(low, high):
    return midpoint(lambda mu: midpoint(lambda phi: angular_power(mu, phi),
                                        0, 2*pi, 16), low, high, 2000)



def check_conservation():
    # Dimensionless example with R=c=1 to compare all four divergences.
    eig = (1/sqrt(2), -1/sqrt(2), 0.0)
    def tensor(point):
        t, *pos = point
        q, dq, ddq = cos(t), -sin(t), -cos(t)
        density = exp(-sum(x*x for x in pos)/2)
        T = [[0.0]*4 for _ in range(4)]
        T[0][0] = q * sum(lam*x*x for lam,x in zip(eig,pos)) * density/2
        for i, lam in enumerate(eig, start=1):
            T[i][0] = T[0][i] = dq*lam*pos[i-1]*density/2
            T[i][i] = ddq*lam*density/2
        return T
    for origin in ([0.42, 0.3, -0.7, 0.2], [-0.9, -0.2, 0.6, 1.1]):
        for h in (0.0001, 0.00005):
            divergence = [0.0]*4
            for i in range(4):
                left, right = origin[:], origin[:]
                left[i] -= h
                right[i] += h
                tl, tr = tensor(left), tensor(right)
                for j in range(4):
                    divergence[j] += (tr[i][j]-tl[i][j])/(2*h)
            assert max(map(abs, divergence)) < 1e-9


def main():
    check_conservation()
    counts = [spectral_moment(5, bins)/HBAR for bins in (480, 960)]
    assert abs(counts[0]/counts[1]-1) < 2e-14
    quad = 1/sqrt(counts[1])
    energy = quad**2 * spectral_moment(6, 960)
    for bins in (32_000, 64_000):
        assert abs(time_domain_energy(quad, bins)/energy - 1) < 3e-12

    a = OMEGA*WIDTH
    lower = 2*(1-1/a)**5*exp(-1-((OMEGA+1/WIDTH)*RADIUS/C)**2)
    tail = tail_moments(0.01*a)
    leakage = 2*fsum(comb(5,k)*tail[k]/a**k for k in range(6))/lower
    log_mode_error = (-a*a - 5*log(a) - log(lower))/(2*log(10))
    mass_floor = quad*(32/(3*e*RADIUS**2) + 16*(OMEGA+1/WIDTH)/(sqrt(3*e)*C*RADIUS)
                       + 4*((OMEGA+1/WIDTH)/C)**2)

    all_sky = angular_integral(-1, 1)
    assert abs(all_sky/(16*pi/5) - 1) < 4e-7
    theta = 0.01
    fraction = angular_integral(cos(theta), 1)/(16*pi/5)
    cap = 2.5*sin(theta/2)**2
    assert 0 < fraction < cap
    visibility_log10 = -1.5*(1-cap)/(cap*log(10))

    print(f"pulse width {WIDTH:.9f} s, quadrupole {quad:.10g} kg m², energy {energy:.10g} J")
    print(f"sufficient rest mass {mass_floor:.8g} kg, compactness at 1000 kg {2*G*1000/(C*C*RADIUS):.6g}")
    print(f"carrier out-of-band norm fraction <= {leakage:.4g}, log10 counter-lobe amplitude ratio <= {log_mode_error:.2f}")
    print(f"source cone fraction {fraction:.10g} <= {cap:.10g}; mean to get one >= {1/cap:.3f}")
    print(f"log10 lost-mode branch visibility at one collected quantum <= {visibility_log10:.3f}")


if __name__ == "__main__":
    main()
