"""Causal, radially stable shell equilibria and their mixed ADM energy."""
from decimal import Decimal as D, localcontext


def critical_slope(a, b):
    stress = (1/(a*b)-1)/4
    return stress + (1/a**2+1/b**2-2)/(4*(1+3*a*b))


def mass_out(radius, mu, mass_in):
    a = (1-2*mass_in/radius).sqrt()
    return mass_in+a*mu-mu**2/(2*radius)


def radial_check(radius, mass_in, mu, a, b, slope):
    """Exact integrated affine EOS about this equilibrium."""
    stress = (1/(a*b)-1)/4
    def energy(r):
        scale = r/radius
        density_ratio = ((1+stress)*scale**(-2*(1+slope)) + slope-stress)/(1+slope)
        return mass_out(r, mu*scale**2*density_ratio, mass_in)
    step = radius*D('1e-15')
    first = (energy(radius+step)-energy(radius-step))/(2*step)
    measured = (energy(radius+step)+energy(radius-step)-2*energy(radius))/step**2
    predicted = 4*mu*b*(1+stress)*(slope-critical_slope(a,b))/radius**2
    assert abs(first) < D('1e-24')
    assert abs(measured-predicted) < D('1e-23')
    return measured


def main():
    lo, hi = D('0.3'), D('0.5')
    for _ in range(180):
        f = (lo+hi)/2
        if 15*f**3+3*f*f-f-1 > 0:
            hi = f
        else:
            lo = f
    root = (lo+hi)/2
    print(f"flat-interior critical lapse {root:.12f}; normalized gain supremum {3/root:.12f}")
    assert critical_slope(D(1),D('0.2')) == D('4.75')
    # Interior rows and a deterministically unstable perturbation of each material.
    tested = 0
    for a in map(D, ('1', '0.92', '0.8', '0.65')):
        for fraction in map(D, ('0.98', '0.85', '0.7')):
            b = a*fraction
            threshold = critical_slope(a,b)
            for shift in map(D, ('-0.002', '0.003')):
                curv = radial_check(D(1),(1-a*a)/2,a-b,a,b,threshold+shift)
                assert (curv>0) == (shift>0)
                tested += 1
    print(f"{tested} finite-difference radial curvature signs")
    for eps in map(D, ('1e-2','1e-4','1e-6')):
        inner = root+eps
        outer_in = (D(1)/3+eps).sqrt()
        outer = outer_in-eps**2
        radius = (1-inner**2)/(1-outer_in**2)
        m1 = (1-inner**2)/2
        mu1, mu2 = 1-inner, radius*(outer_in-outer)
        assert radius>1 and 0<outer<outer_in<1
        for a,b in ((D(1),inner),(outer_in,outer)):
            assert 0 < (1/(a*b)-1)/4 < 1
        c1 = radial_check(D(1),D(0),mu1,D(1),inner,D(1))
        c2 = radial_check(radius,m1,mu2,outer_in,outer,D(1))
        assert c1>0 and c2>0

        transmission = outer/outer_in
        z1, z2 = transmission*inner, outer
        overlap = 1-1/radius
        def adm(local_energy):
            enclosed = mass_out(D(1),mu1-local_energy,D(0))
            return mass_out(radius,mu2+local_energy*z1/z2,enclosed)
        step = D('1e-18')
        mixed = (adm(2*step)-2*adm(step)+adm(D(0)))/step**2
        exterior_gain = -mixed/overlap
        proper_gain = exterior_gain/z1
        assert abs(exterior_gain-transmission/outer_in**2) < D('1e-14')
        assert abs(proper_gain-1/(inner*outer_in**2)) < D('1e-14')
        assert exterior_gain<3 and proper_gain<3/root
        print(f"epsilon={eps:g}, R2/R1={radius:.8f}, gains {exterior_gain:.9f}, {proper_gain:.9f}")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 85
        main()
