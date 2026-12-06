"""Angular loss matrices for a pair of quadrupoles on a bulk elastic support."""

from math import cos, exp, expm1, log1p, pi, sin, sqrt

from tt_conserved_emitter import C, G, OMEGA, RADIUS, angular_power, midpoint


def weights(mu):
    longitudinal = (1-mu**2)**2/4
    transverse = (1-mu**4)/4
    gravitational = 2*mu**2 + longitudinal
    return longitudinal, transverse, gravitational


def complement(channel, argument, bins):
    norms = (4/15, 2/5, 8/5)
    return midpoint(lambda mu: weights(mu)[channel]*2*sin(argument*mu/2)**2,
                    -1, 1, bins)/norms[channel]


def check_angular_projections():
    for mu in (-0.89, -0.01, 0.67, 1.0):
        def direct(phi):
            nx = sqrt(1-mu**2)*cos(phi)
            ny = sqrt(1-mu**2)*sin(phi)
            # e n and its longitudinal and transverse projections.
            dot = (nx*nx-ny*ny)/sqrt(2)
            return dot**2, (nx*nx+ny*ny)/2-dot**2, angular_power(mu, phi)
        for channel, expected in enumerate(weights(mu)):
            value = midpoint(lambda phi: direct(phi)[channel], 0, 2*pi, 32)/(2*pi)
            assert abs(expected-value) < 1e-14


def pair_ratios(distance, speeds, bins):
    deficits = [complement(i, OMEGA*distance/speed, bins)
                for i,speed in enumerate((*speeds, C))]
    # Point contacts: ratio of T/L rates = (3/2)(v_L/v_T)^5.
    shear_ratio = 1.5*(speeds[0]/speeds[1])**5
    loss_odd = (deficits[0] + shear_ratio*deficits[1])/(1+shear_ratio)
    gravity_odd = deficits[2]
    return (2-loss_odd)/(2-gravity_odd), loss_odd/gravity_odd


def main():
    check_angular_projections()
    speeds = (6000.0, 3000.0)
    min_distance = 2*RADIUS
    x_low = [0.99*OMEGA*min_distance/v for v in speeds]
    overlap_bounds = [15/(8*x_low[0]), 5/(4*x_low[1])]
    floor = (1-max(overlap_bounds))/2
    weighted_floor = (1-(overlap_bounds[0]+48*overlap_bounds[1])/49)/2
    print(f"band-wide normalized rate-ratio floor={floor:.9f}, point-contact floor={weighted_floor:.9f}")
    for distance in (0.2, 0.5, 1.0, 2.0):
        coarse = pair_ratios(distance, speeds, 4096)
        even, odd = pair_ratios(distance, speeds, 8192)
        assert min(even, odd) >= weighted_floor
        assert max(abs(coarse[0]/even-1), abs(coarse[1]/odd-1)) < 7e-7
        print(f"D={distance:g} m  even={even:.9g} odd={odd:.9g}")

    density = 3000.0
    mass = 1000.0
    v_long, v_trans = speeds
    rate_per_force_squared = OMEGA**2/(pi*density*mass)*(
        1/(30*v_long**5) + 1/(20*v_trans**5))
    grav = 2*G*mass*RADIUS**2*OMEGA**4/(5*C**5)
    illustrative_material = OMEGA/1e9
    mismatch = sqrt(8*grav/(3*illustrative_material))
    # For a rank-one port (1,1), opposite gravitational responses, use
    # (1,-1)/sqrt(2). A relative complex gain error delta leaves rate |delta|²/2.
    phase_delay = 3*pi/OMEGA
    width = 600/OMEGA
    guide_deficit = -expm1(-(phase_delay/(2*width))**2)
    integrated = midpoint(lambda x: exp(-x*x)*2*sin(x*phase_delay/(2*width))**2,
                          -10, 10, 800)/sqrt(pi)
    assert abs(integrated - guide_deficit) < 1e-15
    rate_ratio = illustrative_material/grav
    minimum_width = phase_delay/(2*sqrt(-log1p(-4/(3*rate_ratio))))
    print(f"reciprocal guide D={v_trans*phase_delay:.9g} m, normalized ratio={guide_deficit/2:.9g}")
    print(f"ideal retuned pulse width for e^-1 budget={minimum_width/(365.25*86400):.7f} years")
    print(f"one-contact drain rate per squared dipole gradient={rate_per_force_squared:.9g} s^-1 N^-2")
    print(f"ideal guided-port relative gain error at e^-1 budget <= {mismatch:.9g}")


if __name__ == "__main__":
    main()
