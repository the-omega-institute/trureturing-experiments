"""Primitive Gaussian angle harmonic at six zeta half-zeros via harmonic theta inversion."""
from collections import defaultdict
from fractions import Fraction
from flint import acb, acb_series, arb, ctx


def eighth_real(a, b):
    real, imag = 1, 0
    for _ in range(8):
        real, imag = real*a-imag*b, real*b+imag*a
    return real


def hecke_value(point, weights, radius):
    total = acb(0)
    for norm, weight in weights.items():
        if weight:
            argument = acb(arb.pi()*norm)
            integral = sum((argument.gamma_upper(order) / argument**order
                            for order in (point+4, 5-point)), acb(0))
            total += weight*integral
    m = radius + 1
    error = 512*arb(m)**9*(-arb.pi()*m*m).exp()/(arb.pi()*m*m-4)
    assert error < arb("2e-59")
    total += acb(arb(0,error), arb(0,error))
    return total*acb(arb.pi())**(point+4)/(4*(point+4).gamma())


def verify():
    ctx.prec, ctx.cap = 168, 2
    radius, weights = 6, defaultdict(int)
    for a in range(-radius, radius+1):
        for b in range(-radius, radius+1):
            if a or b:
                weights[a*a+b*b] += eighth_real(a,b)
    amplitudes = [arb(0), arb(0)]
    for rho in acb.zeta_zeros(1,6):
        point = rho/2
        value = hecke_value(point, weights, radius)
        assert abs(value) > arb("0.85")
        derivative = acb_series([rho,1],prec=2).zeta()[1]
        term = value / (2*point*derivative*(1+acb(2)**(-point)))
        amplitudes[0] += abs(term)
        for a,b in ((2,1),(3,2)):
            prime = a*a+b*b
            cosine = Fraction(eighth_real(a,b), prime**4)
            x = acb(prime)**(-point)
            term *= (1-2*x*cosine.numerator/cosine.denominator+x*x)/(1-x*x)
        amplitudes[1] += abs(term)
        print("gamma, abs Hecke", rho.imag.mid().str(6), abs(value).str(12))
    assert arb("0.26244541460") < amplitudes[0] < arb("0.26244541462")
    assert arb("0.24909964985") < amplitudes[1] < arb("0.24909964987")
    assert arb.pi()*amplitudes[0]/4 > arb("0.20612414662")
    assert 7*arb.pi()*amplitudes[1]/16 > arb("0.34237421312")
    print("amplitudes", amplitudes)
    print("CDF discrepancy constants", arb.pi()*amplitudes[0]/4, 7*arb.pi()*amplitudes[1]/16)


if __name__ == "__main__":
    verify()
