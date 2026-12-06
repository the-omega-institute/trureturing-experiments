"""Forward evolution of a homogeneous scalar on a self-gravitating timelike shell."""
from bisect import bisect_right
import cmath
import math
from timed_shell import K0, R0, surface_state

H, OMEGA = 8., 4000.
AMP_BOUND = 0.003


def orbit(amplitude, t):
    u = (2*t/H) % 1
    x = 1-2*u
    tbase = 1-x*x
    r = R0+amplitude*tbase**4
    speed = amplitude*(2/H)*16*x*tbase**3
    accel = amplitude*(2/H)**2*(-32)*tbase**2*(1-7*x*x)
    return r, speed, accel


def full_phase(amplitude):
    n = 256
    total = 0.
    for i in range(n+1):
        r, speed, _ = orbit(amplitude, H*i/(2*n))
        f = 1-2/r
        rate = math.sqrt(f-(1/f-1)*speed**2)
        total += (1 if i in (0,n) else 2 if i%2 == 0 else 4)*(rate-K0)
    return OMEGA*H*total/(3*n)


def solve_amplitudes():
    assert full_phase(-AMP_BOUND) < -math.pi and full_phase(AMP_BOUND) > math.pi
    result = []
    for j in range(-3,5):
        target = j*math.pi/4
        lo, hi = -AMP_BOUND, AMP_BOUND
        for _ in range(45):
            mid = (lo+hi)/2
            if full_phase(mid) < target:
                lo = mid
            else:
                hi = mid
        result.append((lo+hi)/2)
    return result


def material(amplitude, t):
    r, speed, accel = orbit(amplitude, t)
    f = 1-2/r
    g = math.sqrt(f-speed**2/f)
    _, density, pressure = surface_state(r, speed, accel)
    return g*math.sqrt(density+pressure), (density-pressure)/2


class Potential:
    """One C¹ table on the real field axis, with constant gaps between histories."""
    def __init__(self, amplitudes, n):
        self.fields, self.values, self.slopes = [], [], []
        for j, a in enumerate(amplitudes):
            fields = [float(j)]
            rate, value = material(a, 0)
            values = [value]
            for i in range(n):
                mid, _ = material(a, H*(i+0.5)/n)
                end, v = material(a, H*(i+1)/n)
                fields.append(fields[-1]+H*(rate+4*mid+end)/(6*n))
                values.append(v)
                rate = end
            assert fields[-1] < j+1 and min(values) > 0
            slopes = [0.]+[(values[i+1]-values[i-1])/(fields[i+1]-fields[i-1])
                            for i in range(1,n)]+[0.]
            slopes[n//2] = 0.  # pressure derivative at a radius return
            self.fields.extend(fields)
            self.values.extend(values)
            self.slopes.extend(slopes)

    def sample(self, phi):
        i = bisect_right(self.fields, phi)-1
        if i < 0 or i+1 == len(self.fields):
            return self.values[0], 0.
        delta = self.fields[i+1]-self.fields[i]
        z = (phi-self.fields[i])/delta
        v, w = self.values[i:i+2]
        m, n = self.slopes[i:i+2]
        a = 3*(w-v)-delta*(2*m+n)
        b = 2*(v-w)+delta*(m+n)
        return v+z*(delta*m+z*(a+b*z)), m+z*(2*a+3*b*z)/delta


def evolve(potential, initial_phi, n):
    # Only the scalar potential and initial values enter the forward equations.
    _, rho0, p0 = surface_state(R0,0,0)
    state = (R0, 0., float(initial_phi), math.sqrt(rho0+p0), 0.)
    def rhs(state):
        r, v, phi, pi, _ = state
        pot, slope = potential.sample(phi)
        f = 1-2/r
        inner, outer = math.sqrt(1+v*v), math.sqrt(f+v*v)
        ds_dt = f/outer
        pressure = pi*pi/2-pot
        accel = (8*math.pi*pressure+(inner-outer)/r-1/(r*r*outer))/(1/outer-1/inner)
        return (ds_dt*v, ds_dt*accel, ds_dt*pi, ds_dt*(-2*v*pi/r-slope),
                OMEGA*(inner*ds_dt-K0))

    step = H/n
    half = None
    residual = 0.
    for i in range(n):
        a = rhs(state)
        b = rhs(tuple(z+step*v/2 for z,v in zip(state,a)))
        c = rhs(tuple(z+step*v/2 for z,v in zip(state,b)))
        d = rhs(tuple(z+step*v for z,v in zip(state,c)))
        state = tuple(z+step*(u+2*v+2*w+x)/6 for z,u,v,w,x in zip(state,a,b,c,d))
        r, v, phi, pi, phase = state
        discrepancy = (math.sqrt(1+v*v)-math.sqrt(1-2/r+v*v)
                       -4*math.pi*r*(pi*pi/2+potential.sample(phi)[0]))
        residual = max(residual, abs(discrepancy))
        if i+1 == n//2:
            half = phase
    return half, phase, residual, r


def main():
    amplitudes = solve_amplitudes()
    for n in (128,512):
        model = Potential(amplitudes, n)
        results = [evolve(model,j,2*n) for j in range(8)]
        probs = [5/64]*8
        probs[3] += 3/8
        gaps = [sum(p*cmath.exp(1j*k*out[1]) for p,out in zip(probs,results))
                for k in range(1,8)]
        half = sum(p*cmath.exp(2j*out[0]) for p,out in zip(probs,results))
        err = max(abs(v-3/8) for v in gaps)
        constraint = max(out[2] for out in results)
        returned = max(abs(out[3]-R0) for out in results)
        phase_err = max(abs(out[1]-(j-3)*math.pi/4) for j,out in enumerate(results))
        print(f"{n} material intervals per history: max phase error {phase_err:.3g} rad, "
              f"max harmonic error {err:.3g}, junction residual {constraint:.3g}, "
              f"max return-radius error {returned:.3g} M, half-bin gap 2 {half.real:.9f}")
    assert max(phase_err, err, abs(half-3/8)) < 5e-6
    assert constraint < 1e-8 and returned < 1e-7


if __name__ == "__main__":
    main()
