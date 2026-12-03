"""A finite algebraic index estimator from the two parity classes of five-step loops."""
from collections import Counter
from fractions import Fraction
from itertools import permutations
from pathlib import Path
from runpy import run_path
import json
from flint import arb, ctx


def certificate():
    model=run_path(str(Path(__file__).with_name("ch39-five-step-orientation-loop.py")))
    steps,pairs=model["STEPS"],model["PAIRS"]
    sign,pf,dot=model["permutation_sign"],model["pfaffian"],model["dot"]
    short,long=model["SHORT"],model["LONG"]
    frame=model["split_frame"](short,long)
    tensor=[[0]*6 for _ in range(6)]
    errors={-1:0,1:0}
    classes=Counter()
    for order in permutations(range(5)):
        s=sign(order)
        word=[steps[i] for i in order]
        area=[sum(v[i]*w[j]-v[j]*w[i] for h,v in enumerate(word) for w in word[h+1:]) for i,j in pairs]
        for i,a in enumerate(area):
            for j,b in enumerate(area):
                tensor[i][j]+=s*a*b
        winding=[dot(area,z) for z in frame]
        errors[s]+=sum(m*m*(m*m-1) for m in winding)
        adjacent=(order.index(3)-order.index(2))%5 in (1,4)
        classes[s,adjacent,dot(area,short)*dot(area,long)]+=1
    assert all(tensor[i][j]==(40*(1,-1,1,1,-1,1)[i] if i+j==5 else 0)
               for i in range(6) for j in range(6))
    assert classes=={(1,True,3):30,(1,False,-1):30,(-1,True,-3):30,(-1,False,1):30}
    assert sum(map(pf,frame))==3
    constant=Fraction(max(errors.values()),960)
    ctx.prec=160
    finite={}
    for n in (1,2,3,4,8):
        if n==1:
            y=arb(4)
        elif n==2:
            y=2-arb(2).sqrt()
        else:
            y=2-2*(arb.pi()/n**2).cos()
        estimate=3*(1-y/4)*(1-2*y+y*y/2)
        if n in (1,2):
            assert estimate.contains(0)
        if n==3:
            assert arb(2)<estimate<arb("2.5")
        if n>=4:
            assert arb("2.5")<estimate<3
        finite[str(n)]=estimate.str(16)
    x=arb.pi()/9
    best_error=(x.sin()**2*(2*x).cos()/5)
    assert arb(".0179220")<best_error<arb(".0179221")
    return dict(orbit_size=120,parity_tensor=tensor,parity_quartic_remainder_sums=errors,
                universal_error_constant_for_frame=str(constant),
                exact_flux_index=sum(map(pf,frame)), finite_grid_estimators=finite,
                first_grid_with_nonzero_orientation_contrast=3, first_grid_rounding_to_index=4,
                best_grid_for_two_frame_discrimination=3, critical_absolute_error_one_parity_mean=best_error.str(18))


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
