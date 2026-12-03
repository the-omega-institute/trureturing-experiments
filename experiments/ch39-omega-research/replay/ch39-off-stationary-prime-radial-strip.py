"""Certify the radial sign on an angular strip before imposing the angular equation."""
from collections import Counter
import json
from flint import arb,ctx


def certify():
    ctx.prec,ctx.threads=128,1
    pi=arb.pi()
    lam=arb(1)/20000000
    temp=arb(29)/21
    h=2*(pi*arb("21.4e-9")).sin()
    amplitude=h/(temp*lam)
    ceiling=arb("1.69")
    # With |X|<=1, 0<=L''<=1 and |L'(0)|<=1/19.
    if not 7*arb(1)/19+arb(49)/96 < ceiling:
        raise ArithmeticError("small amplitude")
    leaves=Counter()
    slack=None
    def test(i,j,depth):
        n=2**depth
        phi=arb(i).union(arb(i+1))/(180*n)
        s=arb(1)/4+(amplitude-arb(1)/4)*arb(j).union(arb(j+1))/(64*n)
        u=[(2*pi*(phi+arb(k)/3)).cos() for k in range(3)]
        w=[m*(s*a).exp() for m,a in zip((7,6,6),u)]
        Z=sum(w)
        mean=sum(a*b for a,b in zip(w,u))/Z
        var=sum(w[a]*w[b]*(u[a]-u[b])**2 for a,b in ((0,1),(0,2),(1,2)))/Z**2
        return ceiling-(12*(Z/19).log()/s-5*mean-s*var)
    for i in range(90):  # reflection exchanges the two multiplicity-six arms
        for j in range(64):
            stack=[(i,j,0)]
            while stack:
                a,b,level=stack.pop()
                margin=test(a,b,level)
                if margin>0:
                    leaves[level]+=1
                    slack=margin.lower() if slack is None else min(slack,margin.lower())
                else:
                    if level>=14:
                        raise ArithmeticError(("phase-amplitude box",a,b,level))
                    stack.extend((2*a+da,2*b+db,level+1) for da in (0,1) for db in (0,1))
    depth=max(leaves)
    if sum(count*4**(depth-k) for k,count in leaves.items())!=90*64*4**depth:
        raise ArithmeticError("phase-amplitude cover")
    budget=arb("1.14123e-14")
    floor=budget-lam*h*ceiling
    if not floor>0:
        raise ArithmeticError("radial gap")
    # A feasible orientation that exceeds the inherited conservative budget.
    h2=2*(pi*arb("21.5e-9")).sin()
    s=h2/(temp*lam)
    a,b=7*s.exp(),12*(-s/2).exp()
    z=a+b
    mean=(a-b/2)/z
    var=arb(9)*a*b/(4*z*z)
    at_215=temp*lam**2*(12*(z/19).log()-5*s*mean-s*s*var)
    if not at_215>budget:
        raise ArithmeticError("limitation of the scalar budget")
    return dict(angle_ceiling_nanoturns="21.4",temperature_lower="29/21",B_over_s_cap="1.69",
                phase_amplitude_leaves=dict(sorted(leaves.items())),least_certified_margin=slack.str(17),
                radial_gap_lower=floor.lower().str(17),radial_shell_at_21_5=at_215.str(17))


if __name__=="__main__":
    print(json.dumps(certify(),indent=2))
