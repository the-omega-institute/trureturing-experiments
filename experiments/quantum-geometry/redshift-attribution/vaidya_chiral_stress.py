"""Conditional chiral flux on outgoing Vaidya rays; geometrized initial mass 1."""
from decimal import Decimal, localcontext
from functools import lru_cache
from math import exp, log

INITIAL, FINAL, DURATION = 1.0, 1.3, 3.0


@lru_cache(maxsize=None)
def mass_grid(steps, final_mass):
    """Equally spaced midpoint stages of a smooth, compact ingoing pulse."""
    result = []
    for index in range(2*steps+1):
        s = 1-index/(2*steps)
        if index == 0:
            m = final_mass
        elif index == 2*steps:
            m = INITIAL
        else:
            left, right = exp(-1/s), exp(-1/(1-s))
            m = INITIAL + (final_mass-INITIAL)*left/(left+right)
        result.append(m)
    return result


def variational_rhs(m, state):
    r, j, k, l = state
    a, b, c = m/r**2, -2*m/r**3, 6*m/r**4
    return (0.5-m/r, a*j, b*j*j+a*k, c*j**3+3*b*j*k+a*l)


def advance(state, slope, h):
    return tuple(x+h*dx for x, dx in zip(state, slope))


def backward(r, final_mass, steps):
    values = mass_grid(steps, final_mass)
    state = (r, 1.0, 0.0, 0.0)
    h = -DURATION/steps
    for i in range(steps):
        a = variational_rhs(values[2*i], state)
        b = variational_rhs(values[2*i+1], advance(state, a, h/2))
        c = variational_rhs(values[2*i+1], advance(state, b, h/2))
        d = variational_rhs(values[2*i+2], advance(state, c, h))
        state = advance(state, tuple(x+2*y+2*z+w for x,y,z,w in zip(a,b,c,d)), h/6)
    return state


def label(r, m, v):
    return v-2*(r+2*m*log(r/(2*m)-1))


def final_radius(u):
    lo, hi = 2*FINAL+1e-9, 40.0
    assert label(lo, FINAL, DURATION) > u > label(hi, FINAL, DURATION)
    for _ in range(60):
        mid = (lo+hi)/2
        if label(mid, FINAL, DURATION) > u:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def static_label(r, m):
    """First derivative and Schwarzian of v-2r*(r) at fixed v."""
    gap = r-2*m
    first = -2*r/gap
    second, third = 4*m/gap**2, -8*m/gap**3
    return first, third/first-1.5*(second/first)**2


def readout(r, final_mass=FINAL, steps=80, thin=False):
    initial_r, j, k, l = (r, 1, 0, 0) if thin else backward(r, final_mass, steps)
    pi, si = static_label(initial_r, INITIAL)
    pf, sf = static_label(r, final_mass)
    schwarzian = (si*j*j+l/j-1.5*(k/j)**2-sf)/pf**2
    return log(pi*j/pf), -2*schwarzian


def thin_flux(r, before, after):
    jump = after-before
    return (jump**2*r + 2*jump*(r-2*after)*(r-before))/(r**3*(r-2*before)**2)


def static_backstep(r, mass, dt):
    """Solve r*(earlier) = r*(later) - dt/2 in a Schwarzschild slab."""
    source = label(r, mass, dt)
    earlier = r
    for _ in range(5):
        earlier += (label(earlier, mass, 0)-source)*(earlier-2*mass)/(2*earlier)
    return earlier


def layer_sum(final_r, steps):
    """Compose exact midpoint kicks, accumulating their pulled-back fluxes."""
    r, later_stretch, flux = final_r, 1.0, 0.0
    masses = mass_grid(steps, FINAL)[::2]
    half = DURATION/(2*steps)
    for after, before in zip(masses, masses[1:]):
        r = static_backstep(r, after, half)
        assert r > 2*after
        flux += later_stretch**2*thin_flux(r, before, after)
        later_stretch *= (r-2*after)/(r-2*before)
        r = static_backstep(r, before, half)
    return later_stretch, flux


def interval_ratio(r1, r2):
    initial1, initial2 = (backward(r, FINAL, 160)[0] for r in (r1, r2))
    past = label(initial2, INITIAL, 0)-label(initial1, INITIAL, 0)
    future = label(r2, FINAL, DURATION)-label(r1, FINAL, DURATION)
    mean = past/future
    geometric = exp((readout(r1)[0]+readout(r2)[0])/2)
    return mean, geometric, (geometric/mean)**(1/8)


def decimal_rays(radius):
    """Differentiate five independent scalar rays in their future affine label."""
    with localcontext() as ctx:
        ctx.prec = 50
        D = Decimal
        mi, mf, duration = D(1), D('1.3'), D(3)
        n = 256
        step = -duration/n
        radii = []
        def coordinate(r, mass, v):
            return v-2*(r+2*mass*(r/(2*mass)-1).ln())

        center = D(str(radius))
        u0 = coordinate(center, mf, duration)
        delta = D('0.001')
        for offset in (-2,-1,0,1,2):
            u = u0+offset*delta
            r = center
            for _ in range(8):
                r += (coordinate(r,mf,duration)-u)*(r-2*mf)/(2*r)
            radii.append(r)
        for i in range(n):
            masses = []
            for frac in (D(0),D('0.5'),D(1)):
                s = 1-(D(i)+frac)/n
                if s in (0,1):
                    masses.append(mi+(mf-mi)*s)
                else:
                    a, b = (-1/s).exp(), (-1/(1-s)).exp()
                    masses.append(mi+(mf-mi)*a/(a+b))
            for index, r in enumerate(radii):
                a = D('0.5')-masses[0]/r
                b = D('0.5')-masses[1]/(r+step*a/2)
                c = D('0.5')-masses[1]/(r+step*b/2)
                d = D('0.5')-masses[2]/(r+step*c)
                radii[index] = r+step*(a+2*b+2*c+d)/6
        a,b,c,d,e = [coordinate(r,mi,D(0)) for r in radii]
        first = (a-8*b+8*d-e)/(12*delta)
        second = (-a+16*b-30*c+16*d-e)/(12*delta**2)
        third = (-a+2*b-2*d+e)/(2*delta**3)
        return float(-2*(third/first-D('1.5')*(second/first)**2))


def simpson(func, left, right, count):
    assert count > 0 and count % 2 == 0
    step = (right-left)/count
    terms = func(left)+func(right)
    for j in range(1,count):
        terms += (4 if j%2 else 2)*func(left+j*step)
    return terms*step/3


def energy_window(order):
    center = label(8, FINAL, DURATION)
    width = 4.0
    def weight(u):
        x = (u-center)/width
        if abs(x) >= 1-1e-14:
            return 0.0, 0.0
        w = exp(1-1/(1-x*x))
        slope = -2*x/(width*(1-x*x)**2)
        return w, w*slope*slope

    def integrand(u):
        return weight(u)[0]*readout(final_radius(u))[1]

    left, right = center-width, center+width
    actual = simpson(integrand,left,right,order)
    baseline = -simpson(lambda u: weight(u)[1],left,right,order)
    lower = baseline
    knots = [center+width*k/8 for k in range(-7,8)]
    for a,b in zip(knots,knots[1:]):
        change = (readout(final_radius(b))[0]-readout(final_radius(a))[0]
                  +log(weight(b)[0]/weight(a)[0]))
        lower += change**2/simpson(lambda u: 1/weight(u)[0],a,b,order//4)
    return actual, baseline, lower


def main():
    for r in (6.0,8.0,12.0):
        coarse = readout(r)[1]
        fine = readout(r,steps=160)[1]
        direct = decimal_rays(r)
        assert abs(coarse-fine) < 1e-10 and abs(direct-fine) < 1e-9
        assert abs(readout(r,final_mass=INITIAL)[1]) < 1e-12
        expected = thin_flux(r, INITIAL, FINAL)
        assert abs(readout(r,thin=True)[1]-expected) < 1e-14
        stretch, layers = layer_sum(r, 1024)
        assert abs(stretch-exp(readout(r)[0])) < 1e-8 and abs(layers-fine) < 1e-9
        print(f"r_final={r:g}  normalized stress {fine:.10f}  five-ray {direct:.10f}  layers {layers:.10f}")
    mean, geometric, purity = interval_ratio(6.0, 12.0)
    assert 0 < geometric < mean and 0 < purity < 1
    print(f"interval mean stretch {mean:.10f}, geometric mean {geometric:.10f}, purity ratio {purity:.10f}")
    first, refined = energy_window(512), energy_window(1024)
    assert max(abs(a-b) for a,b in zip(first,refined)) < 3e-8
    actual, baseline, lower = refined
    assert baseline < lower < actual
    print(f"smeared stress {actual:.9f}, unsampled lower {baseline:.9f}, sampled lower {lower:.9f}")


if __name__ == "__main__":
    main()
