"""Check strict material tension and the eight autonomous RN shell clock histories."""
from cmath import exp
from fractions import Fraction
from math import pi, sqrt

from scalar_shell import AMP_BOUND, H, K0, OMEGA, Potential, Shell, evolve, full_phase, solve_amplitudes
from timed_shell import exterior, surface_state


def certify(shell):
    # Bound coordinate speed and acceleration from the two quartic pulses per bin.
    lo, hi = shell.radius-AMP_BOUND, shell.radius+AMP_BOUND
    speed = AMP_BOUND*4*(2/H)
    acceleration = AMP_BOUND*32*(2/H)**2
    assert lo > shell.charge**2  # f increases throughout the interval (M=1).
    fmin, _ = exterior(lo,shell.charge)
    fmax, _ = exterior(hi,shell.charge)
    grad_min = (lo-shell.charge**2)/hi**3
    grad_max = (hi-shell.charge**2)/lo**3
    shell_rate = sqrt(fmin-speed**2/fmin)
    v = speed/shell_rate
    rate_derivative = (2*grad_max*speed*(1+speed**2/fmin**2)
                       + 2*speed*acceleration/fmin)/(2*shell_rate)
    proper_accel = acceleration/shell_rate**2 + speed*rate_derivative/shell_rate**3

    density_min = (1-fmax)/(hi*(sqrt(1+v*v)+sqrt(fmax+v*v)))
    density_max = (1-fmin)/(lo*(1+sqrt(fmin)))
    curvature_error = proper_accel*(1/sqrt(fmin)-1/sqrt(1+v*v))
    pressure_min = -curvature_error+grad_min/sqrt(fmax+v*v)-density_max
    pressure_max = curvature_error+grad_max/sqrt(fmin)-density_min
    kinetic_min = density_min+pressure_min/2-shell.carrier_mass/lo**2
    # density_min, pressure_min/max and kinetic_min are scaled by 4π, 8π and 4π respectively.
    assert pressure_min > -.04677 and pressure_max < -.02266 and kinetic_min > .08117
    # Positive kinetic term plus negative material pressure implies positive V too.
    penalty = (1/fmin-1)*speed**2/(shell_rate+sqrt(fmin))
    cover = OMEGA*H*(grad_min/sqrt(fmax)*AMP_BOUND*128/315-penalty)
    assert cover > pi
    print(f"Certified 8πp in [{pressure_min:.9f}, {pressure_max:.9f}], "
          f"4π scalar kinetic-density sum >= {kinetic_min:.9f}; phase coverage ±{cover:.7f} rad")


def main():
    k = Fraction(17,28)
    q = Fraction(1,2)  # |Q|/R at the common rest radius
    radius = 2/(1-k*k+q*q)
    assert radius == Fraction(1568,691) and q*radius > 1
    assert 1-k < q and q*q < (1-k)*(1+3*k)
    for charge_ratio in (Fraction(1,4), 1-k, q):
        mass_over_r = (1-k*k+charge_ratio**2)/2
        pressure_sign = (1-k)**2-charge_ratio**2
        assert (mass_over_r-charge_ratio)*(1-k+charge_ratio)*2 == pressure_sign*(1+k-charge_ratio)
    # Extremal outer branch: at rest the junction mass is M at every turning radius.
    for turning_radius in (2,3,5):
        lapse = 1-Fraction(1,turning_radius)
        proper_mass = turning_radius*(1-lapse)
        assert proper_mass == 1
        assert proper_mass+(1-proper_mass**2)/(2*turning_radius) == 1
    assert (q*q-(1-k)**2)/(4*k*(1-k)) == Fraction(75,748)
    shell = Shell(float(radius),float(q*radius),.35)
    rate, density, pressure = surface_state(shell.radius,0,0,shell.charge)
    assert abs(rate-K0) < 1e-14 and abs(pressure/density+75/748) < 1e-14
    certify(shell)
    amplitudes = solve_amplitudes(shell)
    endpoints = [full_phase(a,shell) for a in (-AMP_BOUND,AMP_BOUND)]
    print(f"Endpoint excess phases {endpoints[0]:.9f}, {endpoints[1]:.9f} rad")
    for n in (128,512):
        potential = Potential(amplitudes,n,shell)
        results = [evolve(potential,j,2*n,shell) for j in range(8)]
        weights = [5/64]*8
        weights[3] += 3/8
        phase_error = max(abs(row[1]-(j-3)*pi/4) for j,row in enumerate(results))
        gaps = [sum(w*exp(1j*k*row[1]) for w,row in zip(weights,results)) for k in range(1,8)]
        gap_error = max(abs(moment-3/8) for moment in gaps)
        midpoint = sum(w*exp(2j*row[0]) for w,row in zip(weights,results))
        residual = max(row[2] for row in results)
        radial_error = max(abs(row[3]-shell.radius) for row in results)
        print(f"{n} intervals: full phase error {phase_error:.3g}, seven-gap error {gap_error:.3g}, "
              f"constraint {residual:.3g}, return-radius error {radial_error:.3g}, "
              f"midpoint second gap {midpoint.real:.10f}{midpoint.imag:+.3g}i")
    assert max(phase_error,gap_error,abs(midpoint-3/8)) < 5e-6
    assert residual < 1e-8 and radial_error < 1e-7


if __name__ == "__main__":
    main()
