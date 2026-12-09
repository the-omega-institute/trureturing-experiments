"""Effective Bettin--Conrey correction and an unresummed dual cutoff control.

Directed finite diagnostics support written mathematics; no Lean acceptance or
evaluation at original physical roots is asserted. Run with Python >=3.12.
"""
from collections import Counter
from fractions import Fraction
from math import comb
from pathlib import Path
import json
import sys
from flint import arb, acb, fmpq, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 512
counts = Counter()
PI = arb.pi()
GAMMA = arb.const_euler()
KAPPA = (2*PI).log()-GAMMA


def check(ok, key):
    assert ok, key
    counts[key] += 1


def coeffs(k):
    bb = [arb(0)]*(k+1)
    aa = [arb(0)]*(k+1)
    out = [(KAPPA-1)/PI]
    if k == 0:
        return out, aa
    out.append(arb(1)/(2*PI)-out[0])
    for n in range(2,k+1):
        bb[n] = arb(n).zeta()*arb(fmpq.bernoulli(n))/n
        aa[n] = (arb(1)/(n*(n+1))+2*bb[n]
                 +2*sum((comb(n-1,j)*bb[j+2] for j in range(n-1)),arb(0)))
        out.append(((-1)**n)*(aa[n]-arb(1)/n)/PI-out[-1])
    return out, aa


COEFFS, ACOEFFS = coeffs(64)


def poly(z,k):
    w = acb(z)-1
    return sum((COEFFS[j]*w**j for j in range(k+1)),acb(0))


def remainder(z,k):
    ratio = abs(acb(z)-1)*arb(4)/3
    assert ratio < 1
    return arb(3)/2*ratio**(k+1)/(1-ratio)


def gball(z,k=64):
    rr = remainder(z,k)
    return poly(z,k)+acb(arb(0,rr),arb(0,rr))


def mellin(z,T=18):
    z = acb(z)
    logz = z.log()
    def fun(t,analytic):
        s = acb(-arb(1)/2)+acb(0,1)*t
        return s.zeta()*(1-s).zeta()/(PI*s).sin()*(-s*logz).exp()/PI
    # ds=i dt cancels the 1/(pi*i) prefactor. The integrand is meromorphic
    # in t, so its poles automatically give non-finite integration balls.
    value = acb.integral(fun,-T,T,abs_tol=arb(2)**-85,rel_tol=arb(2)**-85,
                         eval_limit=200000,depth_limit=25)
    a = 2*PI/3
    tail = 27/PI**2*(-a*T).exp()*((T+arb(1)/2)/a+1/a**2)
    return value+acb(arb(0,tail),arb(0,tail)), value, tail


def divisor_sieve(n):
    ds = [0]*(n+1)
    for k in range(1,n+1):
        for j in range(k,n+1,k):
            ds[j] += 1
    return ds


def phase_source(z,ds):
    z=acb(z)
    e=(2*PI*acb(0,1)*z).exp()
    power=e
    total=acb(0)
    for n in range(1,len(ds)):
        total += ds[n]*power
        power *= e
    rr=abs(e)
    nn=len(ds)-1
    tail=rr**(nn+1)*((nn+1)/(1-rr)+rr/(1-rr)**2)
    return total+acb(arb(0,tail),arb(0,tail))


def P(z):
    z=acb(z)
    return (arb(1)/4-1/(4*z)+((2*PI*z).log()-GAMMA)/(2*PI*acb(0,1)*z)
            +acb(0,arb(1)/2)*gball(z))


def arithmetic_checks():
    check(abs(ACOEFFS[20]-arb('0.0499998087')) < arb('0.0000000001'),
          'published_twentieth_coefficient')
    for n in range(65):
        check(abs(COEFFS[n]) < arb(3)/2*(arb(4)/3)**n,
              'finite_coefficients_below_cauchy_bound')
    a=2*PI/3
    majorant=27/PI**2*(1/(2*a)+1/a**2)
    check(majorant < arb(3)/2,'whole_disk_majorant')
    check(arb(3)/2+arb(5)/PI*arb(1) < 4,'finite_positive_constants')
    check((-2*PI/5).exp() < arb(1)/3,'top_edge_geometric_ratio')
    for k in range(1,65):
        theta=arb(2)/3
        derivative_tail=arb(9)/4*theta**(k+1)/(k+2)
        partial=sum((arb(3)/2*(arb(4)/3)**m*arb(1)/2**(m+1)/(m+1)
                     for m in range(k+1,k+251)),arb(0))
        check(partial < derivative_tail,'twice_primitive_derivative_tail')
    # Exact divisor identities used in the reciprocal derivative bound.
    ds=divisor_sieve(250)
    for n in range(1,251):
        lhs=sum((Fraction(ds[j],j) for j in range(1,n+1)),Fraction())
        rhs=sum((Fraction(1,a*b) for a in range(1,n+1)
                 for b in range(1,n//a+1)),Fraction())
        harmonic=sum((Fraction(1,j) for j in range(1,n+1)),Fraction())
        check(lhs == rhs,'exact_divisor_hyperbola_sum')
        check(lhs <= harmonic**2,'harmonic_square_majorant')
        check(arb(lhs.numerator)/lhs.denominator <= (1+arb(n).log())**2,
              'logarithmic_derivative_majorant')
    for p in (1,2,8,32,128,1024):
        k=2*p+12
        check(arb(9)/4*(arb(2)/3)**(k+1)/(k+2) < arb(2)**(-p-2),
              'explicit_correction_precision_schedule')
    for k in range(1,49):
        diff=sum((COEFFS[m]*acb(0,arb(1)/2)**(m+1)/(m+1)
                  for m in range(k+1,65)),acb(0))
        bound=arb(9)/4*(arb(2)/3)**(k+1)/(k+2)
        check(abs(diff)<bound,'fixed_base_primitive_derivative_tail')
    a0=166*10**4053
    logcut=32*10**2026
    check(500*(logcut+1)**2 < 314*(a0-18),
          'exact_conditional_uniform_schedule_cost')
    return majorant


def main():
    majorant=arithmetic_checks()
    ds=divisor_sieve(128)
    fixtures=[]
    for z in (acb(1), acb(arb(4)/5,arb(1)/10),
              acb(arb(6)/5,arb(1)/5),acb(1,arb(1)/2)):
        value,raw,tail=mellin(z)
        computed=gball(z)
        check(value.is_finite() and computed.overlaps(value),'independent_mellin_polynomial_overlap')
        check(abs(value)<arb(3)/2,'mellin_disk_value_majorant')
        if z.imag > 0:
            period=phase_source(z,ds)-phase_source(-1/z,ds)/z
            check(period.overlaps(P(z)),'literal_period_identity')
        else:
            check(computed.contains((KAPPA-1)/PI),'period_value_at_one')
        fixtures.append({'z':z.str(35),'g0':value.str(40),'mellin_tail':tail.str(20),
                         'quadrature_radius':raw.rad().str(20),'taylor_radius':remainder(z,64).str(20)})
    # A generic analytic source keeps its affine contribution in the signed
    # three-point functional. This exact rational control detects its omission.
    for den in range(2,25):
        c=Fraction(1,2); x=Fraction(3,4); z=x+Fraction(1,4*den)
        R=Fraction(2,5); slope=Fraction(7,3); intercept=Fraction(-11,7)
        source=lambda t: slope*t+intercept
        signed=source(z)-(1+R)*source(x)+R*source(c)
        check(signed == slope*(z-x-R*(x-c)),'exact_affine_functional')
    result={'kind':'finite directed diagnostics, not Lean or physical endpoints',
            'assertions':dict(counts),'total_assertions':sum(counts.values()),
            'disk_majorant':majorant.str(35),'mellin_fixtures':fixtures,
            'reciprocal_cutoff_necessary_condition':
                '(1+log N)^2 >= (pi/5)*(log(1/delta)-18), for error<=1, delta<=1/2'}
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
