"""Measure the population bias needed for the signed J target across the gauge angle band."""
from pathlib import Path
from runpy import run_path
import json
from flint import acb, arb, ctx


def certificate():
    flavor=run_path(str(Path(__file__).with_name("ch39-chiral-neutral-flavor-phase.py")))
    ctx.prec=256
    matrix=flavor["reference_matrix"]()
    s,t,u,delta=flavor["ckm"]["centers"]
    target=s*t*u*(1-u*u)*((1-s*s)*(1-t*t)).sqrt()*delta.sin()
    low_target=target*999/1000
    high_target=target*1001/1000
    fractions={"six_faces":(221952,222481),
               "six_edges":(7080623907788318976,7258667016988758007)}
    rows={}
    for name,(a,b) in fractions.items():
        observations=[]
        for i in range(16):
            left,right=[(arb("93.405")+arb(".018")*j/16)/10**9 for j in (i,i+1)]
            c=(arb(a)/b).sqrt()*(2*arb.pi()*left.union(right)).cos()
            y=matrix(acb(0,c.acos()/3).exp())
            observations.append(flavor["read"](y)[-1])
        lo=min(v.lower() for v in observations)
        hi=max(v.upper() for v in observations)
        assert 0<lo<=hi<target
        row=dict(positive_J=[lo.str(18),hi.str(18)], best_relative_deficit_lower=(1-hi/target).lower().str(17))
        if name=="six_faces":
            assert hi < low_target
        else:
            assert low_target<lo and hi<high_target
            necessary=(low_target+lo)/(hi+lo)
            sufficient=(low_target+hi)/(hi+lo)
            assert arb(".9997")<necessary<sufficient<1
            row.update(necessary_positive_fraction=necessary.lower().str(18),
                       sufficient_positive_fraction=sufficient.upper().str(18),
                       necessary_log_odds=(necessary/(1-necessary)).log().lower().str(17),
                       sufficient_log_odds=(sufficient/(1-sufficient)).log().upper().str(17))
        rows[name]=row
    return dict(reference_ordinal=11661,reference_J=target.str(20),
                absolute_angle_nanoturns=["93.405","93.423"],relative_tolerance="1/1000",models=rows)


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
