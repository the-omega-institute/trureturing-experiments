"""Check the first accessible three-body terms on a labelled and an exchangeable arc."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, prod

from flint import arb, ctx


def moment(n):
    return Q(0) if n%2 else Q(1, n+1)


def exchangeable():
    coefficients = {}
    for exponents, coeff in (((4,1,1), Q(-32,3)), ((3,2,1), Q(32,3)), ((2,2,2), Q(-32))):
        for ordered in set(permutations(exponents)):
            coefficients[ordered] = coeff
    variance = sum(c*d*prod(moment(i+j)-moment(i)*moment(j) for i,j in zip(k,l,strict=True))
                   for k,c in coefficients.items() for l,d in coefficients.items())
    assert variance == Q(32768,18225)
    for signs, lo, hi in (((1,1,1), Q(-488,135), Q(1024,135)),
                          ((1,1,-1), Q(-2048,135), Q(1312,135))):
        net = []
        for indices in product(range(5), repeat=3):
            val = sum(c*prod(sign**i*Q(comb(j,i),comb(4,i))-moment(i)
                             for i,j,sign in zip(exponents,indices,signs,strict=True))
                      for exponents,c in coefficients.items())
            net.append(val)
        assert min(net)==lo and max(net)==hi
    # The value at the corner (+1,+1,-1) attains the lower Bernstein bound.
    corner = sum(c*prod(sign**i-moment(i) for sign,i in zip((1,1,-1),k,strict=True))
                 for k,c in coefficients.items())
    assert corner == Q(-2048,135)
    assert 2*variance/abs(corner)==Q(32,135)
    assert 2*variance/abs(corner)*Q(3,16)==Q(2,45)


def signal(radius):
    x = 4*radius
    mean = x.sin()/x
    odd = (1-mean)/(2*(2*radius).sin())
    variance = (1+(2*x).sin()/(2*x))/2 - mean**2
    return 2*odd**2*variance/(1-x.cos())


def certify():
    exchangeable()
    odd = 2*moment(2)
    even = 8*(moment(4)-moment(2)**2)
    assert 2*odd**2*even == Q(256,405)
    ctx.prec = 240
    for k in (4,8,16,32):
        r = arb(1)/2**k
        normalized = signal(r)/r**4
        assert normalized > 0
        print("arc half-length 2**-"+str(k), "labelled gap / (c*r^4)", normalized.str(16))
    assert abs(normalized-arb(256)/405) < arb("1e-18")


if __name__ == "__main__":
    certify()
