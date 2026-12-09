"""Replay area measurements across an optical impulse on a null beam."""

from math import cos, cosh, exp, fsum, log, pi, sin, sqrt, ulp
from pathlib import Path
from runpy import run_path

ANEC = Path(__file__).with_name("ch39-measurement-shell-averaging.py")
I = (1.0, 0.0, 0.0, 1.0)
ZERO = (0.0,)*4


def add(x, y, factor=1):
    return tuple(a+factor*b for a,b in zip(x,y))


def multiply(x, y):
    a,b,c,d = x
    e,f,g,h = y
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def trace(x):
    return x[0]+x[3]


def determinant(x):
    return x[0]*x[3]-x[1]*x[2]


def kick():
    # Contracted shell coefficient already includes the delta pullback.
    shell = run_path(str(ANEC))["evaluate"](0.9,0.3,0).shell
    gravitational_constant = 0.02
    ricci = 8*pi*gravitational_constant*shell
    before = (0.031, -0.021, -0.021, -0.013)
    shear = (0.083, 0.047, 0.047, -0.083)
    impulse = add(shear,I,ricci/2)
    after = add(before,impulse,-1)
    assert abs(trace(after)-trace(before)+ricci) < 1e-15
    return ricci,before,after


def free_area(t, slope):
    value = determinant(add(I,slope,t))
    assert value > 0
    assert abs(value-(1+t*trace(slope)+t*t*determinant(slope))) < 2e-15
    return value


def derivative_weights(middle, horizon):
    return (-(horizon+middle)/(horizon*middle),
            horizon/(middle*(horizon-middle)),
            -middle/(horizon*(horizon-middle)))


def check_free(ricci, before, after):
    def check_ambiguous_readings(middle, horizon, error):
        curvature = 4 * error / (middle * (horizon - middle))
        first = lambda t: 1 + 2 * error
        second = lambda t: 1 + curvature * t * (horizon - t)
        for t in (0, middle, horizon):
            shared = (first(t) + second(t)) / 2
            assert abs(shared - first(t)) <= error + 2 * ulp(shared)
            assert abs(shared - second(t)) <= error + 2 * ulp(shared)
        slope_gap = curvature * horizon
        radius = error * sum(map(abs, derivative_weights(middle, horizon)))
        assert abs(slope_gap - 2 * radius) < 1e-14

    for horizon in (0.125, 0.25, 0.5, 1.0):
        centered = (free_area(horizon,after)-2+free_area(-horizon,before))/horizon
        geometric = horizon*(determinant(after)+determinant(before))
        assert abs(centered-(-ricci+geometric)) < 4e-15

        for ratio in (0.2,0.35,0.5,0.68,0.9):
            middle = ratio*horizon
            weights = derivative_weights(middle,horizon)
            areas = (1,free_area(middle,after),free_area(horizon,after))
            estimate = fsum(w*a for w,a in zip(weights,areas))
            noise_bound = sum(map(abs,weights))
            assert abs(estimate-trace(after)) < 4*ulp(1.0)*noise_bound
            assert noise_bound >= 8/horizon-1e-14
            if ratio == 0.5:
                assert abs(noise_bound-8/horizon) < 1e-14
            epsilon = 1e-4
            errors = [epsilon if w > 0 else -epsilon for w in weights]
            check_ambiguous_readings(middle, horizon, epsilon)
            attained_error = fsum(w*e for w,e in zip(weights,errors))
            assert abs(attained_error-epsilon*noise_bound) < 1e-16
        print(f"H={horizon:g}  centered area estimate {centered:.12g}  "
              f"quadratic correction {geometric:.9g}  balanced noise gain {8/horizon:.6g}")


def integrate(tidal, slope, horizon, steps):
    """Integrate D'' = -R D and the arithmetic and logarithmic tent moments."""
    def derivative(t, state):
        beam, velocity, _ = state
        curvature = tidal(t)
        acceleration = multiply(tuple(-x for x in curvature),beam)
        area = determinant(beam)
        assert area > 0
        inverse = (beam[3]/area, -beam[1]/area, -beam[2]/area, beam[0]/area)
        optical = multiply(velocity, inverse)
        area_second = 2*determinant(velocity) - trace(curvature)*area
        log_area_second = -trace(curvature) - trace(multiply(optical, optical))
        weight = 1 - t/horizon
        return velocity, acceleration, tuple(weight*x for x in (area_second, log_area_second))

    def shift(state, increment, factor):
        return (add(state[0],increment[0],factor),
                add(state[1],increment[1],factor),
                add(state[2],increment[2],factor))

    step = horizon/steps
    state = I,slope,(0.0,0.0)
    for i in range(steps):
        t = i*step
        k1 = derivative(t,state)
        k2 = derivative(t+step/2,shift(state,k1,step/2))
        k3 = derivative(t+step/2,shift(state,k2,step/2))
        k4 = derivative(t+step,shift(state,k3,step))
        for term,weight in zip((k1,k2,k3,k4),(1,2,2,1)):
            state = shift(state,term,step*weight/6)
        assert determinant(state[0]) > 0
    return determinant(state[0]),state[2]


def check_regular_tide(ricci,before,after):
    def tide(t):
        return (0.12+0.08*cos(5*t), 0.075*sin(3*t),
                0.075*sin(3*t), -0.015+0.025*cos(4*t))

    horizon = 0.5
    # Max absolute row sum bounds the spectral norm of each symmetric tide.
    rho = 0.275
    slope_bound = max(max(abs(b[0])+abs(b[1]),abs(b[2])+abs(b[3]))
                      for b in (before,after))
    beam_bound = (1+horizon*slope_bound)*cosh(sqrt(rho)*horizon)
    velocity_bound = slope_bound+rho*horizon*beam_bound
    systematic_bound = horizon*(2*velocity_bound**2+2*rho*beam_bound**2)
    estimates = []
    for steps in (64,128,256,512):
        plus, moment_plus = integrate(tide,after,horizon,steps)
        minus, moment_minus = integrate(lambda t: tide(-t), add(ZERO,before,-1),horizon,steps)
        estimate = (plus-2+minus)/horizon
        log_estimate = (log(plus) + log(minus)) / horizon
        assert abs(estimate+ricci-moment_plus[0]-moment_minus[0]) < 3e-12
        truncation_allowance = 2e-11 * (64 / steps)**4
        assert abs(log_estimate + ricci - moment_plus[1] - moment_minus[1]) < (
            truncation_allowance + 100 * ulp(1.0))
        assert log_estimate < -ricci
        assert abs(estimate+ricci) < systematic_bound
        estimates.append(estimate)
    for steps,estimate in zip((64,128,256,512),estimates):
        print(f"Regular convergence steps={steps}  estimate {estimate:.15g}")
    assert abs(estimates[-1]-estimates[-2]) < 5e-11
    assert all(abs(fine-finer) < abs(coarse-fine)/8
               for coarse,fine,finer in zip(estimates,estimates[1:],estimates[2:]))
    print(f"Regular tide H={horizon:g}  area estimate {estimates[-1]:.12g}  "
          f"bias {estimates[-1]+ricci:.9g}  deterministic bound {systematic_bound:.9g}")
    print(f"Regular tide H={horizon:g}  log-area estimate {log_estimate:.12g}")


def check_linear_slabs(ricci):
    horizon = 0.5
    regular_trace = 0.037
    for width in (0.01,0.1,0.5,0.75):
        # First-order area with zero initial derivative at -H. Integrate the
        # constant regular part and the intersected constant-density slab.
        def area(t):
            stop = min(width,t)
            start = max(-horizon,-width)
            slab_integral = ((t-start)**2-(t-stop)**2)/2 if stop > start else 0
            return 1-regular_trace*(t+horizon)**2/2-ricci*slab_integral/(2*width)

        estimate = (area(horizon)-2*area(0)+area(-horizon))/horizon
        transmission = 1-width/(2*horizon) if width <= horizon else horizon/(2*width)
        bias = estimate+ricci*transmission
        assert abs(bias+horizon*regular_trace) < 1e-15
        print(f"Slab half-width={width:g}  linear estimate {estimate:.12g}  "
              f"shell transmission {transmission:.9g}  regular bias {bias:.9g}")


def main():
    ricci,before,after = kick()
    print(f"Shell Ricci impulse {ricci:.12g}  expansion jump {-ricci:.12g}  "
          f"pre/post expansions {trace(before):.9g}, {trace(after):.9g}")
    horizon = 0.1
    sigma = 0.05
    gaussian_bulk_upper = 8*pi*horizon*(2*pi*sigma*sigma)**(-1.5)*exp(-36)
    assert gaussian_bulk_upper < 3e-13
    assert abs((-ricci / 0.02)*horizon - 0.72) < 2e-13
    print(f"Gaussian log-area linear coefficient {(-ricci / 0.02)*horizon:.12g}, "
          f"regular contribution to C/epsilon <= {gaussian_bulk_upper:.12g}")
    check_free(ricci,before,after)
    check_regular_tide(ricci,before,after)
    check_linear_slabs(ricci)


if __name__ == "__main__":
    main()
