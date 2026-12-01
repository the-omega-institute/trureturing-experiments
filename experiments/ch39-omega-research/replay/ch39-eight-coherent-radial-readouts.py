"""Certify eight radial gaps and second moments, and sample all eight scores from one bit stream."""
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, arb_series, ctx

NUMERATORS = (16,17,18,19,24,25,26,27)


def unbiased_eight(bit, randbelow):
    """Return eight signed scores from one retained ordinal.

    Each bit() returns a Boolean or 0/1 from a fresh coherent preparation and
    global projection at that ordinal. Conditional on the ordinal the bits
    are iid Bernoulli with odds equal to its sampling weight. Each randbelow(3)
    returns an independent uniform trit, independent of the ordinal and bits.
    """
    j = 1
    while randbelow(3) == 0:
        j += 1
    half = 2**(j-1)
    first = int(bit())
    left = first + sum(int(bit()) for _ in range(half-1))
    right = sum(int(bit()) for _ in range(half))
    def value(successes, count, t):
        u = min(Fraction(successes, count), Fraction(1, 2))
        return max(u/(1-u)-t,Fraction(0))
    rate = Fraction(2,3**j)
    result=[]
    for n in NUMERATORS:
        t=Fraction(n,512)
        full=value(left+right,2*half,t)
        halves=(value(left,half,t)+value(right,half,t))/2
        result.append(value(first,1,t)+(full-halves)/rate)
    return result


def bounds(v, gap):
    """Bound sum_j E[Delta_j²]/q_j. v is an upper bound for p(1-p)."""
    assert v > 0 and gap > 0
    total=arb(0)
    for j in range(1,68):
        m=2**(j-1)
        fourth=(2*v+12*(m-1)*v*v)/m**3
        # Cauchy-Schwarz and Hoeffding bound the squared update on the crossing event.
        tail=8*fourth.sqrt()*(-m*gap**2).exp()
        smooth=4*fourth
        candidates=[arb(1),8*v/m,smooth+4*(-2*m*gap**2).exp(),smooth+tail]
        total += min(x.upper() for x in candidates) * (arb(3)**j/2)
    m=2**67
    # From here E[D^4] <= (2v+12v²)/m², D the difference of independent half means.
    k=2*v+12*v**2
    # exp(-x) <= 1/x, giving one summable geometric bound for all omitted levels.
    coefficient=4*k+8*k.sqrt()/gap**2
    total += coefficient*(arb(3)**68/2)/m**2/(1-arb(3)/4)
    return total


def certify(replay):
    ctx.prec,ctx.cap=192,3
    xi=run_path(str(replay/'ch39-six-of-seven-arrival-times.py'))['xi']
    c=xi(arb_series([arb(1)/2,1],prec=3)); norm=c[2]/c[0]
    w=[1/(norm*r.imag**2) for r in acb.zeta_zeros(1,6)]
    p=[v/(1+v) for v in w]
    remainder=1-sum(w[:5],arb(0))
    print('A', (1/norm.sqrt()).str(12),'largest p',p[0].str(15))
    second_moment_bounds = (4492, 910, 535, 427, 4203, 306, 218, 186)
    for n, upper in zip(NUMERATORS, second_moment_bounds, strict=True):
        b=arb(n)/(512+n)
        gaps=[min((abs(pi-b)).lower(),(arb(1)/2-pi).lower()) for pi in p[:5]]
        assert p[5]<b
        gaps.append(min((b-p[5]).lower(),(arb(1)/2-p[5]).lower()))
        v=[pi*(1-pi) for pi in p]
        scores=[bounds(var.upper(),g) for var,g in zip(v,gaps,strict=True)]
        sec=sum((wi*si for wi,si in zip(w[:5],scores[:5],strict=True)),arb(0))+remainder*scores[-1]
        # Minkowski gives the joint bound when the initializer uses the first bit of the same block.
        baseline=(1-arb(n)/512)**2*(sum((wi*pi for wi,pi in zip(w[:5],p[:5],strict=True)),arb(0))+remainder*p[5])
        moment=(baseline.sqrt()+sec.sqrt())**2
        assert min(gaps) > arb(".00010867584070")
        assert moment < upper
        print(n,'gap',min(gaps).str(13),'nearest',1+min(range(6),key=lambda i:gaps[i]),
              'second moment <',int(moment.upper().ceil().unique_fmpz()))


if __name__=='__main__':
    certify(Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parent)
