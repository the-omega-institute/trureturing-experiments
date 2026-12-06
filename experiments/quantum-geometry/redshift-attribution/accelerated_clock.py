"""Co-located clock readout in exactly flat spacetime. SI units."""
import cmath
from decimal import Decimal as D, localcontext
import math

C = 299792458
G = 9.81
NU = 4.29e14
HOLD = 100.
LIMIT = 0.4
OMEGA = math.tau*NU


def phase(amplitude, n):
    weighted = 0.
    for i in range(n+1):
        x = 1-2*i/n
        z = amplitude*(1-x*x)**4
        w = amplitude*(2/HOLD)*16*x*(1-x*x)**3
        h = G*z/C**2
        # Rationalization retains the tiny proper-time difference about unity.
        change = (2*h+h*h-(w/C)**2)/(1+math.sqrt((1+h)**2-(w/C)**2))
        weighted += (1 if i in (0,n) else 2 if i%2 == 0 else 4)*change
    return OMEGA*HOLD*weighted/(3*n)


def inertial_phase(amplitude, n=512):
    with localcontext() as ctx:
        ctx.prec = 48
        a, g, c, duration = D(str(amplitude)), D(str(G)), D(C), D(str(HOLD))
        accumulated = D(0)
        for i in range(n+1):
            x = 1-2*D(i)/n
            t = duration*D(i)/(2*n)
            z = a*(1-x*x)**4
            w = a*2/duration*16*x*(1-x*x)**3
            rapidity = g*t/c
            ep = rapidity.exp()
            ch, sh = (ep+1/ep)/2, (ep-1/ep)/2
            lapse = 1+g*z/c**2
            dt_inertial = lapse*ch+(w/c)*sh
            dx_c = lapse*sh+(w/c)*ch
            rate = (dt_inertial**2-dx_c**2).sqrt()
            accumulated += (1 if i in (0,n) else 2 if i%2 == 0 else 4)*(rate-1)
        return float(D(str(OMEGA))*duration*accumulated/(3*n))


def main():
    assert phase(-LIMIT,512) < -math.pi < math.pi < phase(LIMIT,512)
    outcomes = []
    for j in range(-3,5):
        target = j*math.pi/4
        lo, hi = -LIMIT, LIMIT
        for _ in range(50):
            mid = (lo+hi)/2
            if phase(mid,256) < target:
                lo = mid
            else:
                hi = mid
        a = (lo+hi)/2
        actual = inertial_phase(a)
        assert abs(actual-target) < 2e-8
        outcomes.append((5/64+(3/8 if j == 0 else 0),actual))
        print(f"j={j:+d}, peak {a:+.9f} m, full phase {actual:+.9f} rad")
    for k in range(1,8):
        assert abs(sum(p*cmath.exp(1j*k*v) for p,v in outcomes)-3/8) < 1e-7
    half = sum(p*cmath.exp(1j*v) for p,v in outcomes)
    assert abs(half-3/8) < 1e-8
    eheight, espeed = 0.001, 0.01
    vmax = LIMIT*(2/HOLD)*4+espeed
    # Rate derivatives use a loose analytic floor instead of subtracting
    # sub-double relative offsets from unity.
    floor, ceiling = 0.999999, 1.000001
    assert G*(LIMIT+eheight)/C**2 < 1e-10 and vmax/C < 1e-7
    bias = OMEGA*HOLD*(ceiling*G*eheight+vmax*espeed)/(C**2*floor)
    print(f"half-bin second-gap coherence {half.real:.9f}, exponential {math.sqrt(3/8):.9f}")
    print(f"midpoint coherence error from bounded transport offsets <= {bias:.7f}")
    assert bias < 0.031


if __name__ == "__main__":
    main()
