"""Independent scalar-derivative Euclidean review of complete rational tails.

Uses the finite floor-generating-function recurrence, differentiated twice.
No arb_series or producer r536 imports. Directed arithmetic supports the
written-mathematics certificate; it is not Lean or original-root acceptance.
"""
from fractions import Fraction as F
from math import ceil, gcd
from pathlib import Path
import hashlib
import json
import sys
import time
from flint import arb, ctx

sys.set_int_max_str_digits(60000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
CHECKS = 0


def ck(x):
    global CHECKS
    assert x
    CHECKS += 1


def aa(x):
    x = F(x)
    return arb(x.numerator)/x.denominator


def bern(x):
    x = F(x) % 1
    return x*x-x+F(1, 6)


def mul(x, y):
    return (x[0]*y[0], x[0]*y[1]+x[1]*y[0],
            x[0]*y[2]+2*x[1]*y[1]+x[2]*y[0])


class ScalarJet:
    """Twice differentiate G=sum X^k Y^floor((ak+b)/m).

    For normalized 0<=a,b<m and y=floor((a(n-1)+b)/m),
    (1-X)G = 1-X^n Y^y +(Y-1)G(y,m,m+a-1-b,a;Y,X).
    Normalization is G=Y^qb*G(normalized;X*Y^qa,Y).
    Exponents of the auxiliary derivative variable are stored as integer
    numerators over the original phase modulus; no series library is used.
    """
    def __init__(self, length, start, phase):
        phase = F(phase) % 1
        a, m = phase.numerator, phase.denominator
        self.modulus = m
        b = (a*start) % m
        self.offset = b
        self.frames = []
        n = length
        cx, ex, cy, ey = 1, a, 0, -m
        while True:
            qa, a0 = divmod(a, m)
            qb, b0 = divmod(b, m)
            fc, fe = qb*cy, qb*ey
            cx, ex = cx+qa*cy, ex+qa*ey
            assert cx >= 1
            y = (a0*(n-1)+b0)//m if a0 and n else 0
            self.frames.append((n, y, cx, ex, cy, ey, fc, fe))
            if not y:
                break
            n, a, b, m = y, m, m+a0-1-b0, a0
            cx, ex, cy, ey = cy, ey, cx, ex

    def exponential(self, t, c, e, complement=False):
        if c in self._cache:
            v,one_minus = self._cache[c]
        else:
            exponent = -c*t
            if exponent < -self._bound:
                # exp(-B)<2^-B for B>0. Keep an interval, never a zero.
                v = arb(0,arb(2)**(-self._bound))
                one_minus = 1-v
                self._bounded_exp_calls += 1
            elif exponent < -1:
                v = exponent.exp()
                one_minus = 1-v
            else:
                em1 = exponent.expm1()
                v = 1+em1
                one_minus = -em1
            self._cache[c] = (v,one_minus)
        slope = arb(e)/self.modulus
        if complement:
            return (one_minus, -v*slope, -v*slope*slope)
        return (v, v*slope, v*slope*slope)

    def evaluate(self, t):
        self._cache = {}
        self._bound = 4*ctx.prec+4*self.modulus.bit_length()+256
        self._bounded_exp_calls = 0
        child = None
        for n,y,cx,ex,cy,ey,fc,fe in reversed(self.frames):
            num = self.exponential(t,n*cx+y*cy,n*ex+y*ey,True)
            if child is not None:
                z = self.exponential(t,cy,ey)
                ym1 = (-self._cache[cy][1],z[1],z[2])
                prod = mul(ym1,child)
                num = tuple(x+y for x,y in zip(num,prod))
            den = self.exponential(t,cx,ex,True)
            v = num[0]/den[0]
            d = (num[1]-den[1]*v)/den[0]
            d2 = (num[2]-den[2]*v-2*den[1]*d)/den[0]
            child = mul(self.exponential(t,fc,fe),(v,d,d2))
        val = mul(self.exponential(t,0,self.offset),child)
        return val[2]-val[1]+val[0]/6


def finite_tests():
    ctx.prec = 400
    for q in range(1,10):
        for a in range(q):
            if gcd(a,q) != 1:
                continue
            for start in [1,2,13,10**25+7]:
                for length in [1,2,9,25]:
                    ev = ScalarJet(length,start,F(a,q))
                    for t in [aa(F(1,17)),aa(F(3,2))]:
                        literal = sum((aa(bern((start+k)*F(a,q)))*(-k*t).exp()
                                       for k in range(length)),arb(0))
                        ck(ev.evaluate(t).overlaps(literal))


def schedule():
    # p=8 independently yields ell=1/3, M=42, R=12, 55 nodes.
    ell = F(1,3)
    M = int((60*arb(2).log()).ceil().unique_fmpz())
    R = int((3*arb(40).log()).ceil().unique_fmpz())
    ck((M,R)==(42,12))
    s,T = (-42*aa(ell)).exp(),(12*aa(ell)).exp()
    Edisc = 27/((2*arb.pi()**2).exp()-1)
    Eleft = s/8+5*s*s/8+s*s*s/12
    Eright = (-T).exp()*(arb(1)/8+5*(T+1)/4+(T*T+2*T+2)/4)
    E = Edisc+Eleft+Eright
    ck(E < arb(2)**(-17))
    return ell,M,R,E,{'discretization':Edisc.str(40),
                    'left':Eleft.str(40),'right':Eright.str(40)}


def huge_nodes(bits=32768, indices=(-42,-12,0,6,12)):
    ctx.prec = bits
    source = ROOT/'r529/review/scale_review.json'
    data = json.loads(source.read_text())
    a,q = map(int,data['minimum_fraction'])
    delta = F(*map(int,data['physical_phase_width']))
    n = ceil(1/(2*delta))
    x,z = F(a,q)-delta/2,F(a,q)+delta/2
    started = time.monotonic()
    evs = [ScalarJet(s.denominator,n+1,s) for s in [x,z]]
    ell,M,R,E,parts = schedule()
    rows=[]
    for j in indices:
        s0 = time.monotonic()
        r = (aa(ell)*j).exp()
        t = r/n
        vals=[]
        bounded=[]
        for ev,phase in zip(evs,[x,z]):
            value=ev.evaluate(t)
            exponent=-phase.denominator*t
            if exponent < -ev._bound:
                period_denom=1-arb(0,arb(2)**(-ev._bound))
            else:
                period_denom=-exponent.expm1()
            vals.append((-(n+1)*t).exp()*value/period_denom)
            bounded.append(ev._bounded_exp_calls)
        literal = r*r*(vals[1]-vals[0])/aa(delta*n*n)
        # Normalize by delta, which avoids displaying thousands of zeros.
        normalized = literal/aa(delta)
        ck(normalized.is_finite())
        rows.append({'j':j,'literal_over_delta':normalized.str(60),
                     'rounding_radius_over_delta':normalized.rad().str(30),
                     'bounded_exponential_calls':bounded,
                     'seconds':round(time.monotonic()-s0,6)})
        HERE.joinpath('scalar_jet_nodes.json').write_text(json.dumps({'bits':bits,'rows':rows},indent=2)+'\n')
        print(json.dumps(rows[-1]),flush=True)
    return {'scope':'chosen symmetric scale fixture, not physical roots or even box containment',
            'input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
            'N_bits':n.bit_length(),'q_digits':len(str(q)),
            'phase_denominator_bits':[s.denominator.bit_length() for s in [x,z]],
            'levels':[len(ev.frames) for ev in evs],'bits':bits,'nodes_reviewed':len(indices),
            'ell':str(ell),'M':M,'R':R,'relative_radius':E.str(50),
            'analytic_radius_over_delta':(E*aa(q*q*delta)).str(50),
            'parts':parts,'rows':rows,'seconds':round(time.monotonic()-started,6)}


def main():
    finite_tests()
    bits = int(sys.argv[1]) if len(sys.argv)>1 else 32768
    indices = tuple(map(int,sys.argv[2:])) if len(sys.argv)>2 else (-42,-12,0,6,12)
    result={'finite_supporting_assertions':CHECKS,'physical_scale_review':huge_nodes(bits,indices)}
    result['supporting_assertions']=CHECKS
    result['unbounded_exp_baseline']={'exit_code':130,'measured_elapsed_lower_bound_seconds':369,
         'completed_node_output':False,'result':'No node certificate emitted; replaced huge-argument exp calls by directed exp(-B)<2^-B enclosures.'}
    result['program_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    HERE.joinpath('scalar_jet_review.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':
    main()
