#!/usr/bin/env python3
"""Certify a global short-line Gram bound and the heavy Dirac flow exclusion."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from flint import arb, ctx

ctx.prec, ctx.threads = 128, 1
PI = arb.pi()
TWO_PI = 2*PI
NORM = 8*PI**2
P = (5, -3, -2)
J = (F(23, 6), -F(111, 10), F(109, 15))
C = (F(17, 10), F(3, 2), F(2))
D = (F(17, 20), F(9, 4), F(8))
FIELDS = ((1, 2, 3, 10, 10**9), (-4, 1, 3, 9, 10**9),
          (2, 1, 3, 9, 10**9), (-3, 2, 1, 15, 10**9),
          (6, 1, 1, 9, 10**9), (1, 2, 3, 2, 0), (-4, 1, 3, 1, 0))
CHARGES = tuple(row[0] for row in FIELDS[:5])
SM = ((F(41, 10), -F(19, 6), -7),
      ((F(199, 50), F(27, 10), F(44, 5)),
       (F(9, 10), F(35, 6), 12), (F(11, 10), F(9, 2), -26)))
T = arb(2*10**13).log()
STEP = F(1, 8)
CUT = F(59, 2)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def B(x):
    x = F(x)
    return arb(x.numerator)/x.denominator


def dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


def coeff(q, weak, color, copies, scalar):
    casimir = (F(q*q, 60), F(3, 4) if weak == 2 else 0,
               F(4, 3) if color == 3 else 0)
    index = (casimir[0]*weak*color, F(color, 2) if weak == 2 else 0,
             F(weak, 2) if color == 3 else 0)
    b = tuple(copies*F(1 if scalar else 4, 3)*v for v in index)
    adjoint = (0, 2, 3)
    matrix = tuple(tuple(copies*index[i]*(4*casimir[j] +
                         (F(2 if scalar else 20, 3)*adjoint[i] if i == j else 0))
                         for j in range(3)) for i in range(3))
    return b, matrix


SECTORS = (SM, *(coeff(q,w,c,n,True) for q,w,c,n,_ in FIELDS),
           *(coeff(q,w,c,1,False) for q,w,c,_,_ in FIELDS[:5]),
           coeff(6,1,1,80,False))
ROWS = ((1,0,0), (0,1,0), (0,0,1), P, J,
        (F(-1,4),1,0), (F(-1,4),0,1))
PROJECTIONS = tuple(tuple((B(dot(row,b))/TWO_PI,
                           tuple(B(dot(row,col))/NORM for col in zip(*matrix)))
                          for b,matrix in SECTORS) for row in ROWS)
TOP = tuple(B(dot(row,C))/(4*PI*NORM) for row in ROWS)

SHELLS = Counter(sum(x*x for x in n)+sum(n)**2 for n in product(range(-8,9),repeat=4))


def theta(a, nonzero=False):
    require(a >= B(F(7,10)), "theta summation rate")
    x = (-a).exp()
    total = sum(count*x**q for q,count in SHELLS.items() if q or not nonzero)
    tail = 80*9**3*x**81/(1-B(F(10,9)**3)*x**19)
    return (total+tail).upper()


def gram():
    step = (0,0,1,-1,0)
    # Pullback by R^2 sends the third and fourth values to the first and second.
    rotated = step[2:]+step[:2]
    for sign in (-1,1):
        lift = tuple(x+sign*y for x,y in zip(step,rotated))
        require(sum(lift)==0 and sorted(lift)==[-1,-1,0,1,1], "two Gram lines")
    require((B(".36").exp()*theta(arb(3))+B(".48")) < B("1.985"), "global Gram constant")
    require(theta(arb(5)) < B("1.025"), "trace five")
    # List all rational zero-character exceptions on the full circle.
    all_centers = {}
    for q in CHARGES:
        centers = sorted({((F(j)-F(1,2))/q)%1 for j in range(abs(q))})
        require(len(centers)==abs(q) and all((F(1,2)+q*x)%1==0 for x in centers), "exceptions")
        for center in centers:
            all_centers.setdefault(center, []).append(q)
        print("q",q,"zero-role",",".join(map(str,centers)))
    require(len(all_centers)==13, "distinct exceptional points")
    require({x: charges for x, charges in all_centers.items() if len(charges)>1} ==
            {F(1,2): [1,-3], F(1,4): [2,6], F(3,4): [2,6]}, "exception intersections")
    print("Gram: s > 0.48 r^2 for r>0; K(a)<4.1 exp(-0.48(a-5)r^2) for a>=5.")


def grid():
    times = [B(i*STEP) for i in range(int(CUT/STEP)+1)]
    # The last window is conditional on remaining within the positive gauge flow.
    times += [B(CUT+i*STEP) for i in range(1, int((F(306,10)-CUT)/STEP)+1)]
    times.append(T)
    data = []
    for left,right in zip(times,times[1:]):
        a_low=(arb(2*10**13)*(-right).exp())**2
        a_high=(arb(2*10**13)*(-left).exp())**2
        # At the last time a=1 exactly. All other lower heat parameters exceed 1.
        if right==T:
            a_low=arb(1)
        base=theta(a_low)
        flat=theta(a_low*B(F(17,20)**2),True)
        data.append((left,right,a_low,a_high,base,flat))
    return data


def heat(cell, lo, hi):
    _,_,al,ah,base,flat=cell
    weights=[arb(1)]
    for q,_,_,_,mass in FIELDS:
        m=B(F(mass,2*10**16)**2)
        low=(-ah*(m+2*(q*hi)**2)).exp()
        high=min(base, ((-al*(m+2*(q*lo)**2)).exp()+flat).upper())
        weights.append(low.lower().union(high))
    for q in CHARGES:
        r=arb(1)/2-abs(q)*hi
        g=B(".48")*r*r
        # A sharper half-role estimate is valid when the shift leaves a
        # positive lower bound on the smallest singular value.
        root=B(".12").sqrt()-arb(2).sqrt()*abs(q)*hi
        if root>0 and root**2>g:
            g=root**2
        bound=4*base
        if al>=5:
            bound=min(bound,(B("4.1")*(-(al-5)*g).exp()).upper())
        weights.append(arb(0).union(bound))
    low=4*(-ah*(B(".25")+72*hi**2)).exp()
    high=4*base*(-al/4).exp()
    weights.append(low.lower().union(high.upper()))
    return weights


def vector_coefficients(weights):
    return tuple((sum(w*b for w,(b,_) in zip(weights,rows)),
                  tuple(sum(w*m[j] for w,(_,m) in zip(weights,rows)) for j in range(3)))
                 for rows in PROJECTIONS)


def rate(coefficients, inv, y2, row):
    b,m=coefficients[row]
    return -b-dot(m,inv)+TOP[row]*y2


def check_arc(lo,hi,cells):
    state=tuple(4*PI/B(g)**2 for g in (".467453",".63811","1.0583"))
    z=2*B(".8573").union(B(".8659")).log()
    p=dot(P,state)
    j=dot(tuple(map(B,J)),state)
    min_spread=None
    end_state=None
    for cell in cells:
        left,right=cell[:2]
        h=right-left
        coeffs=vector_coefficients(heat(cell,lo,hi))
        if right<=B(CUT):
            pad=arb(2)
            tube=tuple(a+arb(0,pad) for a in state)
            z_tube=z+arb(0,B(".1"))
            require(all(a>0 for a in tube),f"positive tube at {left}, {lo}")
            inv=tuple(1/a for a in tube)
            y2=z_tube.exp()
            v=tuple(rate(coeffs,inv,y2,k) for k in range(3))
            vz=B(F(9,2))*y2/NORM-TWO_PI*2*dot(tuple(map(B,D)),inv)/NORM
            require(all(h*abs(x)<pad for x in v) and h*abs(vz)<B(".1"),
                    f"first exit at {left}, {lo}: {v}, {vz}")
            vp,vj=(rate(coeffs,inv,y2,k) for k in (3,4))
            time=arb(0).union(h)
            pspan=p+time*vp
            jspan=j+time*vj
            state=tuple(a+h*x for a,x in zip(state,v))
            z+=h*vz
            p+=h*vp
            j+=h*vj
            if right==B(CUT):
                end_state=(state[1]-state[0]/4,state[2]-state[0]/4)
        else:
            require(end_state is not None, "conditional state available")
            inv=arb(0).union(B(F(1,15)))
            # P has zero direct top feedback. Its A1 coefficient must be
            # nonnegative, so the unknown 1/A1 can only decrease P'.
            require(coeffs[3][1][0]>=0 and TOP[3]==0, f"high-scale P sign at {left}")
            b,m=coeffs[3]
            vp=-b-m[1]*inv-m[2]*inv
            pspan=p+arb(0).union(h)*vp
            jspan=arb(0)
            p+=h*vp
            lower=[]
            for k,previous in zip((5,6),end_state):
                b,m=coeffs[k]
                require(m[0]<=0 and TOP[k]>0,f"high-scale relative row {k} at {left}: {m[0]}")
                velocity=(-b-m[1]*inv-m[2]*inv).lower()
                require(previous+arb(0).union(h)*velocity>15,
                        f"relative lower tube {k} at {left}: {previous}")
                lower.append((previous+h*velocity).lower())
            end_state=tuple(lower)
        spread=max((-pspan/5).lower(),(-jspan/B(F(111,10))).lower())
        require(spread>B(".001"),f"unclosed at t={left}, d={lo}: P={pspan}, J={jspan}")
        min_spread=spread if min_spread is None else min(min_spread,spread)
    return min_spread


def main():
    gram()
    require(sum(P)==sum(J)==0 and dot(P,SM[0])==44 and dot(J,SM[0])==0,
            "projection definitions")
    require(dot(P,C)==0 and dot(J,C)==F(22,5), "top projection")
    require(sum(x for x in P if x>0)==5 and sum(x for x in J if x>0)==F(111,10),
            "spread normalization")
    require(SECTORS[-1][0]==(64,0,0) and SECTORS[-1][1][0][0]==F(576,5),
            "80 identical heavy vector towers before rank-four heat weight")
    cells=grid()
    start=F("1e-5")
    cap=F(".025")
    best=None
    count=0
    while start<cap:
        end=min(cap,start*F(6,5))
        margin=check_arc(B(start),B(end),cells)
        best=margin if best is None else min(best,margin)
        count+=1
        print("closed",str(start),str(end),margin.str(10),flush=True)
        start=end
    require(count==43 and best>B(".833"), "complete arc with uniform reported floor")
    require(2*(cap-F("1e-5"))==F(2499,50000), "reflected arc Haar measure")
    print("certified arc count",count,"spread >",best.str(12),"; strict common floor 0.833")


if __name__=="__main__":
    main()
