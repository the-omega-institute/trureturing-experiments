"""Rational replay of both shell-force signs from finite prime-clock readouts."""
from fractions import Fraction as F
from math import factorial,isqrt
from pathlib import Path
import json

S=2**112
class Interval:
    """Inclusive bounds on a common dyadic grid. Only integer arithmetic after conversion."""
    def __init__(self,lo,hi=None):
        self.lo=lo
        self.hi=lo if hi is None else hi
    @classmethod
    def rational(cls,lo,hi=None):
        lo=F(lo)*S
        hi=lo if hi is None else F(hi)*S
        return cls(lo.numerator//lo.denominator,-((-hi.numerator)//hi.denominator))
    def __add__(self,other):
        return Interval(self.lo+other.lo,self.hi+other.hi)
    def __neg__(self):
        return Interval(-self.hi,-self.lo)
    def __sub__(self,other):
        return self+-other
    def __mul__(self,other):
        v=[x*y for x in (self.lo,self.hi) for y in (other.lo,other.hi)]
        return Interval(min(v)//S,-((-max(v))//S))
    def inv_positive(self):
        if self.lo<=0:raise ArithmeticError('division by a nonpositive interval')
        return Interval(S*S//self.hi,-((-S*S)//self.lo))
    def abs_bound(self):
        return F(max(abs(self.lo),abs(self.hi)),S)

R=Interval.rational
def atan_interval(x):
    a=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(12))
    return R(a,a+x**25/25)
PI=R(16)*atan_interval(F(1,5))-R(4)*atan_interval(F(1,239))
SQRT3=Interval(isqrt(3*S*S),isqrt(3*S*S)+1)
ROTATIONS=[(R(1),R(0)),(R(F(-1,2)),SQRT3*R(F(1,2))),(R(F(-1,2)),-SQRT3*R(F(1,2)))]


def product(x,y):
    a,b=x;c,d=y
    return (a*c-b*d,a*d+b*c)


def sincos(x):
    """Degree 3 and 2 near zero; symmetric Taylor remainders."""
    xs=x*x
    v=x.abs_bound()
    rem_s=v**4/factorial(4)
    rem_c=v**3/factorial(3)
    return x-x*xs*R(F(1,6))+R(-rem_s,rem_s),R(1)-xs*R(F(1,2))+R(-rem_c,rem_c)


def exp_small(x):
    v=x.abs_bound()
    if v>F(1,2):raise ArithmeticError('Taylor domain')
    t=R(1)
    for k in range(8,0,-1):
        t=R(1)+x*t*R(F(1,k))
    rem=v**9*2/factorial(9)
    return t+R(-rem,rem)


def force(tick,phase_cells,bits):
    # The two equal-label examples have negative d. Here t=|d| is outward.
    t=R(F(tick,10**14))
    sine,cosine=sincos(-(R(2)*PI*t))
    scale=R(F(21*20_000_000,29))
    arm=((R(1)-cosine)*scale,-sine*scale)
    vel=(-sine,cosine)
    center=R('18.2125915802','18.2125936297')*t*(R(2)*PI*R(F(1,20_000_000))).inv_positive()
    value=R(0)
    for coord in phase_cells:
        phase=tuple(R(F(k,2**bits),F(k+1,2**bits)) for k in coord)
        for mult,rotation in zip((7,6,6),ROTATIONS):
            state=product(phase,rotation)
            weight=R(mult)*exp_small(-product(state,arm)[0])
            value=value+weight*(center+product(state,vel)[0])
    return value


def signs(data):
    result=[]
    for row in data:
        cells=row['cells']
        b=row['bits']
        bounds=[]
        for p in range(1,b+1):
            coarse=[[k//2**(b-p) for k in pair] for pair in cells]
            left,right=[force(t,coarse,p) for t in row['ticks']]
            if left.hi<0<right.lo:
                bounds=[p,left.hi,right.lo]
                break
        if not bounds:raise ArithmeticError('no finite force separation')
        result.append(dict(ordinal=row['ordinal'],bits_per_coordinate=bounds[0],dyadic_denominator=S,
                           inner_numerator_upper=bounds[1],outer_numerator_lower=bounds[2]))
    return result


if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('ch39-equal-label-phase-cells.json').read_bytes())
    print(json.dumps(signs(data),indent=2))
