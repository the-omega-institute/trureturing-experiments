"""Mixed ADM derivatives, free radial supports, and a heralded two-clock readout."""
import cmath
import itertools
import math
from decimal import Decimal as D, localcontext

from late_clock_transfer import minor, partial_transpose
from stable_transfer_gain import mass_out, critical_slope


def osculating_mass(r, radius, mu, stress, slope):
    scale = r/radius
    density = ((1+stress)*scale**(-2*(1+slope)) + slope-stress)/(1+slope)
    return mu*scale**2*density


def modes(inner_ratio, outer_root=D("0.8"), outer_frequency=D("0.15")):
    radii = (D(1), D(2))
    inner_mass = (1-D('0.7')**2)/2
    a = (D(1), (1-inner_mass).sqrt())
    b = (D('0.7'), outer_root)
    downstream = (b[1]/a[1], D(1))
    rates = tuple(p*x for p,x in zip(downstream,b))
    mu = tuple(r*(left-right) for r,left,right in zip(radii,a,b))
    stress = tuple((1/(left*right)-1)/4 for left,right in zip(a,b))
    frequencies = (outer_frequency*D(inner_ratio), outer_frequency)
    inertia = tuple(p*m/(left*z*z) for p,m,left,z in zip(downstream,mu,a,rates))
    stiffness = tuple(m*w*w for m,w in zip(inertia,frequencies))
    slope = tuple(critical_slope(a[i], b[i]) +
                  stiffness[i]*radii[i]**2/(4*downstream[i]*mu[i]*b[i]*(1+stress[i]))
                  for i in range(2))
    assert all(0<v<=1 for v in slope)
    eta = rates[0]/rates[1]
    force = (rates[1]*inner_mass/(a[1]*b[0]*radii[0]**2),
             -rates[1]*b[0]*inner_mass/(a[1]**3*radii[1]**2))
    frozen = -rates[0]**2/downstream[0]*(1/(1-2*inner_mass)-1/(2-2*inner_mass))

    def energy(r1, r2, load, speeds=(D(0), D(0))):
        enclosed = D(0)
        for i, (radius, shift) in enumerate(((r1,-load), (r2,eta*load))):
            proper = osculating_mass(radius,radii[i],mu[i],stress[i],slope[i])+shift
            if speeds[i] == 0:
                enclosed = mass_out(radius,proper,enclosed)
            else:
                moving = (1-2*enclosed/radius+(speeds[i]/rates[i])**2).sqrt()
                enclosed += proper*moving-proper**2/(2*radius)
        return enclosed

    step = D('1e-15')
    point = (D(1),D(2),D(0))
    expected = ((stiffness[0],0,-force[0]),(0,stiffness[1],-force[1]),
                (-force[0],-force[1],frozen))
    error = D(0)
    for i,j in itertools.combinations_with_replacement(range(3),2):
        mixed = D(0)
        for left,right in itertools.product((-1,1), repeat=2):
            args = list(point)
            args[i] += left*step
            args[j] += right*step
            mixed += left*right*energy(*args)
        error = max(error,abs(mixed/(4*step**2)-expected[i][j]))
    base = energy(*point)
    for i in range(2):
        speed = [D(0),D(0)]
        speed[i] = step
        measured = 2*(energy(*point,speed)-base)/step**2
        error = max(error,abs(measured-inertia[i]))
    assert error < D('1e-25'), error
    return tuple(map(float, frequencies)), tuple(float(f*f/m) for f,m in zip(force,inertia)), float(frozen)


def ppt_minus(p,q,visibility,angle):
    return ((1-p*q)*(1-p*q*visibility**4)
            -visibility**2*(p*p+q*q-2*p*q*math.cos(angle)))


def check_herald():
    # Reduced state with a common Gaussian radial record, before local phase removal.
    for p,q,v,angle in itertools.product((0,0.375,1), (0.5,1), (0,0.3,0.98,1), (0,1.7,math.pi)):
        state = [[0j]*4 for _ in range(4)]
        for i,j in itertools.product(range(4),repeat=2):
            a,b = divmod(i,2)
            c,d = divmod(j,2)
            state[i][j] = (p**(a!=c)*q**(b!=d)*v**((a+b-c-d)**2)
                           *cmath.exp(1j*angle*(a*b-c*d))/4)
        pt = partial_transpose(state)
        dets = [minor(pt,idx) for n in range(1,5)
                for idx in itertools.combinations(range(4),n)]
        assert (min(dets)<-1e-12) == (ppt_minus(p,q,v,angle)<-1e-12)


def main():
    check_herald()
    time = 2*math.pi/0.15
    freqs, weights, frozen = modes('1')
    lam = math.pi/(time*(-frozen+sum(k/w**2 for k,w in zip(weights,freqs))))
    print(f"T={time:.9f}, h^2/hbar={lam:.12f}")
    for ratio in ('1', '0.5', '0.1', '0.01'):
        freqs, weights, frozen = modes(ratio)
        phase = relaxed = -lam*frozen*time
        loss = 0.0
        for w,k in zip(freqs,weights):
            u = w*time
            scale = lam*k/w**3
            phase += scale*(u-math.sin(u))
            relaxed += scale*u
            loss += scale*math.sin(u/2)**2
        visibility = math.exp(-loss)
        score = ppt_minus(3/8,1/2,visibility,phase)
        assert (score<0) == (ratio=='1')
        print(f"{ratio:>4}: relaxed/pi={relaxed/math.pi:.6f}, finite/pi={phase/math.pi:.6f}, "
              f"visibility={visibility:.6g}, PT block det={score:.9f}")


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 82
        main()
