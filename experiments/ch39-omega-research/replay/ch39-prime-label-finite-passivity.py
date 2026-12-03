"""First activatable copy count for the two selected finite prime distributions."""
from fractions import Fraction as F
from pathlib import Path
import json
from flint import arb,ctx


def check(test,description):
    if not test:raise ArithmeticError(description)


def bound(m,r,s):
    return m*s*(1+(m-1)*s)**(r-1)-(m+1)*(1-s)**r


def certify():
    ctx.prec=160
    source=json.loads(Path(__file__).with_name('ch39-monotone-label-energy-selection.json').read_bytes())
    cases=[(4677296508,[2,3],5,3),(5172506638,[2,3,5],7,2)]
    result=[]
    for row,(n,primes,next_prime,r) in zip(source,cases):
        check(row['ordinal']==n and row['unique_prefix']==primes,'input energy certificate')
        m=len(primes)
        for j in range(1,r):check(primes[-1]**j<=next_prime*2**(j-1),'earlier copy activation')
        hi,lo=primes[-1]**r,next_prime*2**(r-1)
        check(hi>lo,'one-swap witness')
        low,high=F(0),F(1)
        for _ in range(48):
            mid=(low+high)/2
            if bound(m,r,mid)<0:low=mid
            else:high=mid
        lower=arb(low.numerator)/low.denominator
        gap=arb(row['other_prefix_energy_gap_lower']).lower()
        tau=(arb(29)/21)/20_000_000**2
        penalty=-tau*(1+lower*(-gap/tau).expm1()).log()
        work=(arb(hi)/lo).log()/m**r
        check(penalty>0 and work>0,'strict penalty and work')
        result.append(dict(ordinal=n,prime_prefix=primes,first_active_copies=r,
                           occupied_product=hi,empty_product=lo,population_denominator=m**r,
                           dimensionless_swap_work=work.lower().str(18),outside_prefix_lower=str(low),
                           outside_prefix_decimal=lower.lower().str(16),shell_excess_lower=penalty.lower().str(18)))
    return result


if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
