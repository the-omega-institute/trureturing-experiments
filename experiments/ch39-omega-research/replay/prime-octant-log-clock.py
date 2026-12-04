"""Check prime-power occupancy and the RH error budget of a norm-five log clock.

All cuts are open on the left and closed on the right. A word is selected by
its initial phase. The remaining entries describe the same sample after known
rotor steps and do not require those dilated scales to be prime powers.
"""
from bisect import bisect_right
from math import isqrt

from flint import arb, ctx

ctx.prec = 192
beta = (arb.pi() - (arb(4)/3).atan()) / (2*arb.pi())
period = arb(5).log()/beta
constant = arb(7)/8


def floor_certified(value):
    integer = value.floor().unique_fmpz()
    assert integer is not None, value
    return int(integer)


def boundaries(scale, length):
    phases = []
    for step in range(length):
        for quarter in range(4):
            unwrapped = arb(quarter)/4 - step*beta
            phases.append(unwrapped-floor_certified(unwrapped))
    phases.sort(key=float)
    phases.append(arb(1))
    assert phases[0] == 0
    assert all(a < b for a,b in zip(phases,phases[1:]))
    return [scale*(phase*period).exp() for phase in phases]


def prime_power_sample(scale):
    maximum = floor_certified(scale*period.exp())
    prime = bytearray([1])*(maximum+1)
    prime[:2] = bytes(2)
    for p in range(2,isqrt(maximum)+1):
        if prime[p]:
            prime[p*p::p] = bytes((maximum-p*p)//p+1)
    samples = []
    for p in range(2,maximum+1):
        if prime[p]:
            n = p
            while n<=maximum:
                if n>scale:
                    samples.append((n,p))
                n *= p
    return sorted(samples)


def occupied_range(scale, last_full, missing, expected_count):
    observations = prime_power_sample(scale)
    samples = [n for n,_ in observations]
    assert len(samples) == expected_count
    for length in (last_full,last_full+1):
        cuts = [floor_certified(v) for v in boundaries(scale,length)]
        indices = [bisect_right(samples,x) for x in cuts]
        empty = [(a+1,b) for a,b,l,r in zip(cuts,cuts[1:],indices,indices[1:]) if l==r]
        assert empty == ([] if length==last_full else [missing])
    cuts = boundaries(scale,last_full)
    offsets = [bisect_right(samples,floor_certified(x)) for x in cuts]
    masses = [sum((arb(p).log()/n for n,p in observations[i:j]),arb(0))
              for i,j in zip(offsets,offsets[1:])]
    total_mass = sum(masses,arb(0))
    differences = [mass/total_mass - (b/a).log()/period
                   for a,b,mass in zip(cuts,cuts[1:],masses)]
    variation = sum(map(abs,differences),arb(0))/2
    lower,upper = ("0.03443967","0.03443968") if scale==5000 else ("0.05313861","0.05313863")
    assert arb(lower)<variation<arb(upper)
    print("Measured probability TV at length",last_full,variation.str(14))
    print(scale,expected_count,"prime powers;",4*last_full,"occupied words at length",last_full,
          "; first missing integer interval",missing)


def rh_lower_masses(scale,length):
    cuts = boundaries(scale,length)
    errors = [constant*x.sqrt()*x.log()**2 for x in cuts]
    return [b-a-left-right for a,b,left,right in zip(cuts,cuts[1:],errors,errors[1:])]


def verify():
    occupied_range(5000,92,(7130,7147),39578)
    occupied_range(10000,329,(12856,12888),74751)
    for scale,last_full in ((10**6,2),(10**8,7),(10**10,83),(10**12,477)):
        assert all(x>0 for x in rh_lower_masses(scale,last_full))
        assert any(x<0 for x in rh_lower_masses(scale,last_full+1))
        print(scale,"endpoint bounds certify all",4*last_full,"words at length",last_full)
    assert arb("4.56686463") < period < arb("4.56686464")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to check the interval certificates.")
    verify()
