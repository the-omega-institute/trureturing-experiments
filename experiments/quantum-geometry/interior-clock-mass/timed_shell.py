"""A passive eight-level clock in a controlled Israel shell. Units G=c=M=1."""
import cmath
import math

K0 = 17/28
R0 = 2/(1-K0**2)
H = 100
OMEGA = 10
MAX_AMP = 0.05


def trajectory(amplitude, u):
    """Radius and coordinate-time derivatives over one half of a bin."""
    v = u*(1-u)
    dv = 1-2*u
    r = R0 + amplitude*64*v**3
    speed = amplitude*192*v*v*dv*2/H
    accel = amplitude*384*(v*dv*dv-v*v)*(2/H)**2
    return r, speed, accel


def geometry(amplitude, u):
    return surface_state(*trajectory(amplitude, u))


def exterior(r, charge):
    """RN metric function and half its radial derivative, in exterior ADM units."""
    return 1-2/r+(charge/r)**2, (r-charge**2)/r**3


def surface_state(r, speed, accel, charge=0.):
    f, half_gradient = exterior(r, charge)
    df = 2*speed*half_gradient
    shell_rate = math.sqrt(f-speed*speed/f)
    core_rate = math.sqrt(f-(1/f-1)*speed*speed)
    v = speed/shell_rate
    d_shell = (df*(1+speed**2/f**2)-2*speed*accel/f)/(2*shell_rate)
    a = accel/shell_rate**2-speed*d_shell/shell_rate**3
    inner, outer = math.sqrt(1+v*v), math.sqrt(f+v*v)
    density = (inner-outer)/(4*math.pi*r)
    pressure = ((a+half_gradient)/outer-a/inner-(inner-outer)/r)/(8*math.pi)
    assert abs(core_rate/shell_rate-inner) < 5e-15
    assert abs(f/shell_rate-outer) < 5e-15
    return core_rate, density, pressure


def phase(amplitude, n):
    """Composite Simpson on either equal pulse, scaled to the full bin."""
    total = 0.0
    for i in range(n+1):
        r, w, _ = trajectory(amplitude, i/n)
        f = 1-2/r
        rate = math.sqrt(f-(1/f-1)*w*w)
        total += (1 if i in (0, n) else 2 if i%2 == 0 else 4)*(rate-K0)
    return OMEGA*H*total/(3*n)


def uniform_bounds():
    rmin, rmax = R0-MAX_AMP, R0+MAX_AMP
    fmin, fmax = 1-2/rmin, 1-2/rmax
    speed, accel = MAX_AMP*12*2/H, MAX_AMP*120*(2/H)**2
    rate = math.sqrt(fmin-speed**2/fmin)
    v = speed/rate
    drate = (2*speed/rmin**2*(1+speed**2/fmin**2)+2*speed*accel/fmin)/(2*rate)
    a = accel/rate**2+speed*drate/rate**3
    # D=4πσ and K=a(1/beta+ - 1/beta-) + 1/(R² beta+).
    dmin = (1-fmax)/(rmax*(math.sqrt(1+v*v)+math.sqrt(fmax+v*v)))
    kmin = 1/(rmax**2*math.sqrt(fmax+v*v))-a/math.sqrt(fmin)
    kmax = (1/rmin**2+a)/math.sqrt(fmin)
    assert rate > 0 and kmin > -dmin and kmax < 3*dmin
    slope = 1/(rmax**2*math.sqrt(fmax))
    penalty = (1/fmin-1)*speed**2/(rate+math.sqrt(fmin))
    cover = OMEGA*H*(slope*MAX_AMP*16/35-penalty)
    assert cover > math.pi
    print(f"Uniform dσ_shell/dt >= {rate:.6f}, 4π density >= {dmin:.6f}, "
          f"K in [{kmin:.6f},{kmax:.6f}], endpoint phase margin {cover-math.pi:.6f} rad")


def main():
    uniform_bounds()
    s = 3/8
    law = []
    for j in range(-3, 5):
        target = j*math.pi/4
        lo, hi = -MAX_AMP, MAX_AMP
        for _ in range(45):
            mid = (lo+hi)/2
            if phase(mid, 128) < target:
                lo = mid
            else:
                hi = mid
        a = (lo+hi)/2
        angle = phase(a, 2048)
        assert abs(angle-target) < 2e-7
        # Check 4πR²σ against the independent work integral -∫p d(4πR²)
        # over a quarter pulse, whose change of area is nonzero.
        n = 512
        areas, masses, forces = [], [], []
        for i in range(n+1):
            u = i/(2*n)
            r, _, _ = trajectory(a, u)
            _, density, pressure = geometry(a, u)
            area = 4*math.pi*r*r
            areas.append(area)
            masses.append(area*density)
            forces.append(pressure)
        work = -sum((forces[i]+forces[i+1])*(areas[i+1]-areas[i])/2 for i in range(n))
        assert abs(masses[-1]-masses[0]-work) < 2e-9
        weight = (1-s)/8 + (s if j == 0 else 0)
        law.append((weight, angle))
        print(f"j={j:+d}  radius amplitude {a:+.9f} M  full phase {angle:+.9f} rad")
    for k in range(1, 8):
        assert abs(sum(p*cmath.exp(1j*k*a) for p, a in law)-s) < 1e-6
    half = sum(p*cmath.exp(1j*a) for p, a in law)  # gap 2, half the duration
    assert abs(half-s) < 1e-7
    print(f"Second gap at half-bin: shell {half.real:.9f}, exponential {math.sqrt(s):.9f}")


if __name__ == "__main__":
    main()
