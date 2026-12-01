"""Cosines of the shell flavor clock under the gamma^-2 xi residue prior."""
from math import isqrt
from flint import acb, arb, arb_series, ctx


def residue_moments(frequency, order):
    ctx.cap = 3
    s = arb_series([arb(1)/2,1],prec=3)
    xi = s*(s-1)/2*(-s*arb.pi().log()/2).exp()*(s/2).gamma()*s.zeta()
    mass = xi[2]/xi[0]
    last = int((frequency*order).exp().upper().ceil().unique_fmpz())
    sieve = bytearray([1])*(last+1)
    for p in range(2,isqrt(last)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((last-p*p)//p+1)
    powers = []
    for p in range(2,last+1):
        if sieve[p]:
            logp=arb(p).log()
            n=p
            while n<=last:
                powers.append((n,logp/arb(n).sqrt()))
                n*=p
    powers.sort()
    a,b = arb(0),arb(0)
    j = 0
    moments = [arb(1)]
    for k in range(1,order+1):
        t = frequency*k
        limit = t.exp()
        while j<len(powers) and powers[j][0] < limit:
            n,weight=powers[j]
            a+=weight; b+=weight*arb(n).log()
            j+=1
        assert j==len(powers) or limit<powers[j][0]
        lerch=acb((-2*t).exp()).lerch_phi(2,arb(1)/4).real
        psi=4*((t/2).exp()+(-t/2).exp()-2)-t*a+b
        psi+=t/2*((arb(1)/4).digamma()-arb.pi().log())
        psi+=(arb(2).zeta(arb(1)/4)-(-t/2).exp()*lerch)/4
        moments.append(1-psi/(2*mass))
        assert -1 < moments[-1] < 1
    return mass,moments
