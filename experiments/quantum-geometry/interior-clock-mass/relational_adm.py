"""Equal ADM mass, a finite relational-clock POVM, and nonlinear reference calibration."""
from cmath import exp
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from itertools import product
from math import pi, sqrt

from shell_transfer_overlap import four_levels, mixed, response, transfer


def interior(radius, exterior_root, proper):
    return (radius/2)*(1-(exterior_root+proper/radius)**2)


def main():
    r = Q(120)
    root = Q(76,120)
    marker = (43,25,25,3)
    masses = [interior(r,root,n) for n in marker]
    total = r*(1-root*root)/2
    assert mixed(masses) == 0 and mixed(marker) == -4
    for m,n in zip(masses,marker):
        a = root+n/r
        assert 0 < root < a < 1 and a*a == 1-2*m/r
        assert m+n*a-Q(n*n)/(2*r) == total
        assert 0 <= (1/(a*root)-1)/4 < 1
    print(f"interior masses (denominator 240): {[int(m*240) for m in masses]}")
    print(f"total ADM {total}, inner mixed {mixed(masses)}, clock mixed {mixed(marker)}")
    dim = 64
    plus_product = [0.5]*4
    cumulative = [[0j]*4 for _ in range(4)]
    # A non-flat preparation checks that uniform marker statistics do not rely on |++>.
    for weights in (plus_product,[0.5j,sqrt(0.5),-0.5,0]):
        for tick in range(dim):
            bra = [exp(2j*pi*tick*n/dim)/sqrt(dim) for n in range(dim)]
            projected = [amp*bra[n] for amp,n in zip(weights,marker)]
            probability = sum(abs(z)**2 for z in projected)
            assert abs(probability-1/dim) < 1e-14
            if weights is plus_product:
                for i,j in product(range(4), repeat=2):
                    cumulative[i][j] += projected[i]*projected[j].conjugate()
                if tick == 8:
                    conc = 2*abs(projected[0]*projected[3]-projected[1]*projected[2])/probability
                    assert abs(conc-1) < 1e-14
                    print(f"tick 8 probability {probability:g}; conditional logical concurrence {conc:.9f}")
    for i,j in product(range(4), repeat=2):
        assert abs(cumulative[i][j]-0.25*(marker[i]==marker[j])) < 1e-14
    for perturbed in (marker, (43,24,25,3), (43,25,25,4)):
        mu0,mu1,mu2,mu3 = perturbed
        delta = mixed(perturbed)
        x,y = mu1-mu0,mu2-mu0
        calibrated = -(root+mu0/r)*delta-(2*x*y+2*(x+y)*delta+delta**2)/(2*r)
        assert calibrated == mixed([interior(r,root,n) for n in perturbed])
    for radius in (120,240,480):
        a = [(1-2*float(m)/radius)**0.5 for m in masses]
        relational = -radius*mixed(a)
        shift_product = float((masses[1]-masses[0])*(masses[2]-masses[0]))
        assert shift_product/(radius*a[0]**3) < relational < shift_product/(radius*a[-1]**3)
        print(f"additive interior, outer radius {radius}, relational mixed energy {relational:.9f}")

    with localcontext() as ctx:
        ctx.prec = 85
        r_outer = D(50)
        rates,_ = response()
        levels = four_levels(transfer(rates,0,2),transfer(rates,1,3),D('1e-12'))
        exterior_root = D('0.9')
        roots = [(1-2*m/r_outer).sqrt() for m in levels]
        assert all(a>exterior_root for a in roots)
        reference = [r_outer*(a-exterior_root) for a in roots]
        observed = -mixed(reference)/mixed(levels)
        expected = 1/roots[0]
        assert abs(observed-expected) < D('1e-23')
        print(f"matched inner shell transfers: ratio {observed:.12f}, redshift factor {expected:.12f}")


if __name__ == "__main__":
    main()
