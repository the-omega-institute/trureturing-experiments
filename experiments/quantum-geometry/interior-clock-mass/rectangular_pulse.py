"""Compare joint and Ramsey-accessible preparation gaps for a finite rectangular pulse."""
from math import acos, cos, expm1, sin, sqrt

from sudden_ramsey import ROOTS, shell_scale


def evolve(state, duration, angle, coupling, steps):
    """Integrate in pulse-fraction time. The signed logical rotation is angle."""
    levels = len(state)//2
    ladder = [coupling*sqrt(i) for i in range(levels+1)]
    def velocity(v):
        ground, excited = v[:levels], v[levels:]
        padded = [0j] + excited + [0j]
        lower = [-1j*duration*i*a - angle*b/2 for i,(a,b) in enumerate(zip(ground,excited))]
        upper = [angle*ground[i]/2 - 1j*duration*(i*b + ladder[i]*padded[i]
                 + ladder[i+1]*padded[i+2]) for i,b in enumerate(excited)]
        return lower+upper

    for _ in range(steps):
        a = velocity(state)
        b = velocity([v+x/(2*steps) for v,x in zip(state,a)])
        c = velocity([v+x/(2*steps) for v,x in zip(state,b)])
        d = velocity([v+x/steps for v,x in zip(state,c)])
        state = [v+(a0+2*b0+2*c0+d0)/(6*steps)
                 for v,a0,b0,c0,d0 in zip(state,a,b,c,d)]
    assert abs(sum(abs(z)**2 for z in state)-1) < 1e-8
    return state


def dot(left, right):
    return sum(a.conjugate()*b for a,b in zip(left,right))


def pulse_distances(delta, beta, g, levels, steps):
    groups = []
    for angle in (beta,-beta):
        states = []
        for seed in (0,1):
            v = [0j]*(2*levels)
            v[seed*levels] = 1
            states.append(evolve(v,delta,angle,g,steps))
        groups.append(states)

    def clock_lower_coherence(states):
        return sum(dot(v[:levels], v[levels:]) for v in states)/2

    # Z exact symmetry on the actual outputs, including the two discarded coin branches.
    for seed,(a,b) in enumerate(zip(*groups)):
        assert max(abs(y-(-1)**(seed + int(i>=levels))*x)
                   for i,(x,y) in enumerate(zip(a,b))) < 1e-9
    gap = clock_lower_coherence(groups[0]) - clock_lower_coherence(groups[1])
    blocks = [[v[:levels] for v in groups[0]], [v[levels:] for v in groups[0]]]
    grams = [[[dot(a,b) for b in cols] for a in cols] for cols in blocks]
    m,n = grams
    def det(h):
        return max(0.,(h[0][0]*h[1][1] - h[0][1]*h[1][0]).real)
    tr = sum(m[i][j]*n[j][i] for i in range(2) for j in range(2)).real
    joint = sqrt(tr + 2*sqrt(det(m)*det(n)))
    return joint, gap


def bounds(delta, beta, g):
    # ∫(δ−v) sin(v) sin(βv/δ) dv, using (1−cos x)/x² in a stable form.
    def kernel(x):
        return 0.5 if x == 0 else 2*(sin(x/2)/x)**2
    integral = delta**2*(kernel(delta-beta) - kernel(delta+beta))/2
    strength = 2*g*g*delta**2
    wick_tail = delta*strength*expm1(strength)
    logical = g*g*abs(integral) + wick_tail
    joint = abs(g)*delta*(1-cos(beta))/beta*(1+4*abs(g)*sin(delta/2)**2)
    return joint, logical, -1j*g*g*integral, wick_tail


def main():
    spring, _, omega = shell_scale(ROOTS[3])
    g = 1e-22/sqrt(2*1e-19*spring*omega)
    beta = acos(1-2*0.25)
    for delta in (0.2,0.1,0.05):
        coarse_joint, coarse_clock = pulse_distances(delta,beta,g,8,96)
        joint, clock = pulse_distances(delta,beta,g,12,192)
        joint_cap, clock_cap, quadratic, tail = bounds(delta,beta,g)
        assert max(abs(joint-coarse_joint), abs(clock-coarse_clock)) < 1e-8
        assert joint <= joint_cap and abs(clock) <= clock_cap
        assert abs(clock-quadratic) <= tail
        print(f"ωτ={delta:.2f}: joint {joint:.9g} ≤ {joint_cap:.9g}, "
              f"full-hold Ramsey {abs(clock):.9g} ≤ {clock_cap:.9g}, signed {-clock.imag:.9g}")


if __name__ == "__main__":
    main()
