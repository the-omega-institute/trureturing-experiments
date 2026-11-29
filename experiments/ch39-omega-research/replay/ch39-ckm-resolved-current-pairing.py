"""冻结六味结点塔在保留全部 CKM 分味强度时的四维带电横向极化差。"""
from itertools import permutations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


def roots(spring, mass, gain):
    pi = arb.pi()
    def residual(t):
        reaction = spring/t-mass*t+gain*t/(t*t-1)
        return reaction*(pi*t).cos()-(pi*t).sin()
    def isolate(lo,hi):
        sign = 1 if residual(lo)>0 else -1
        assert sign*residual(lo)>0>sign*residual(hi)
        for _ in range(70):
            mid = (lo+hi)/2
            value = sign*residual(mid)
            if value>0:
                lo = mid
            else:
                assert value<0
                hi = mid
        return lo.union(hi)
    low = isolate(arb(".49999985"),arb(".499999999999"))
    high = isolate(1/(1+gain/(spring-mass-1)).sqrt(),1-gain/(4*spring))
    return low,high


def swap_gap(up, down):
    z_low, z_high = arb(1)/4, arb(4)
    def integrand(u,analytic):
        weight = u*(1-u)
        def readout(x,y):
            squared = (1-u)*x*x+u*y*y
            def term(z):
                return (squared/z+2*weight)*(1+weight*z/squared).log(analytic=analytic)
            return term(z_low)-term(z_high)
        x0,x1 = up
        y0,y1 = down
        return readout(x0,y1)+readout(x1,y0)-readout(x0,y0)-readout(x1,y1)
    answer = acb.integral(integrand,0,1,abs_tol=arb("1e-26"),rel_tol=arb("1e-26"))
    assert answer.imag.contains(0)
    return arb(134)/111*3/(4*arb.pi())*answer.real


def verify():
    ctx.prec = 192
    root = Path(__file__).resolve().parent
    inputs = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
    y = list(map(arb,inputs["CENTERS"][:6]))
    common = 27830/(y[2]**2-y[1]**2)
    spring, mass = 2612342-common*y[1]**2,arb(".02143")
    modes = [roots(spring,mass,common*v*v) for v in y]
    gaps = [[swap_gap(up,down) for down in modes[3:]] for up in modes[:3]]
    assert arb(".02072350") < gaps[2][2] < arb(".02072352")
    for row in gaps:
        print("下奇底三味的交换量",*(v.str(14) for v in row))
    totals = [sum(gaps[i][j] for i,j in enumerate(perm)) for perm in permutations(range(3))]
    full = totals[0]
    for value in totals[1:]:
        full = full.union(value)
    print("任意幺正三代混合的总交换量范围",min(v.lower() for v in totals).str(16),
          max(v.upper() for v in totals).str(16))
    assert arb(".06245633044")<full<arb(".06245633074")


if __name__=="__main__":
    verify()
