"""Check the four-angle block, prime choice and energy over the full local phase window."""
from pathlib import Path
import argparse,json
from flint import arb,acb,ctx

HERE=Path(__file__).resolve().parent


def certificate(source):
    ctx.prec=160
    read=lambda root,name:json.loads((root/(name+".json")).read_bytes())
    point=read(HERE,"ch39-outer-four-form-stable-crossing")
    geom=read(HERE,"ch39-outer-four-wilson-vacuum")
    bounds=read(HERE,"ch39-prime-two-top-endpoints")
    gauge=read(source,"ch39-outer-actual-zero-exact-gauge")
    ref=gauge["actual_zeros"][str(point["ordinal"])]["arithmetic"]
    assert ref["strip_counts"]==[2852211510,2852211511] and bounds["ordinal"]==point["ordinal"]==geom["ordinal"]
    heights=[arb(str(m))*arb(2)**e for m,e in ref["height_dyadics"]]
    angle=arb(point["angle_nanoturns"])/10**9
    x=arb(bounds["local_log_scale_bounds"][0]).union(arb(bounds["local_log_scale_bounds"][1]))
    phi=arb(bounds["phase_offsets_turns"][0]).union(arb(bounds["phase_offsets_turns"][1]))
    turn=2*arb.pi()
    T=arb(29)/21
    lam=arb(1)/20000000
    tau=T*lam**2
    base=acb(0,arb(2).log()*heights[0].union(heights[1])).exp()
    z=base*acb(0,turn*phi).exp()
    w=acb(-arb(1)/2,arb(3).sqrt()/2)
    pref=tau*(10*x).exp()
    scale=x.exp()/(T*lam)
    rot=acb(0,turn*angle).exp()
    offset=acb(-2*(arb.pi()*angle).sin()**2,(turn*angle).sin())
    spins=[z,z*w,z*w.conjugate()]
    arms=[scale*offset*v for v in spins]
    kk=[v.real for v in arms]
    rates=[(scale*acb(0,turn)*rot*v).real for v in spins]
    acc=[(-scale*turn**2*rot*v).real for v in spins]
    weights=[n*k.exp() for n,k in zip((7,6,6),kk)]
    def mean(arr):
        return sum(a*b for a,b in zip(weights,arr))/sum(weights)
    variance=sum(weights[i]*weights[j]*(rates[i]-rates[j])**2 for i,j in ((0,1),(0,2),(1,2)))/sum(weights)**2
    wd=-pref*mean(rates)
    wdd=-pref*(mean(acc)+variance)
    first_phi=-pref*mean([(acb(0,turn)*u).real for u in arms])
    energy=arb("5e-16")+phi*first_phi
    magnitude=abs(scale*offset)
    prime_margin=sum(weights)/38-(7*magnitude.exp()+12*(-magnitude/2).exp())/57
    # Outside the short-line heat term, the only mass-ratio loss in the proven
    # lower bound multiplies a positive part of the unattenuated curvature cap.
    hmax0=arb(geom["matter_hessian_norm"])
    loss=hmax0*(lam*(-x).exp())**2*arb.pi()**2*(arb(864)/5)/3
    hmin=(12*x).exp()*(arb(geom["matter_hessian_min"])-loss)
    hmax=(12*x).exp()*hmax0
    coordinate_cap=2*hmax*abs(angle)+abs(wd)
    angular=hmin-arb(4)/5*abs(wdd)-(2*coordinate_cap)**2
    assert angular>arb("1.99") and energy>arb("4.99e-16") and prime_margin>0
    return dict(ordinal=point["ordinal"],phase_window_nanoturns=[-1700,700],
                angular_block_relative_lower=angular.lower().str(16),
                radial_second_lower=bounds["radial_second"][0],
                energy_lower=energy.lower().str(16),energy_upper=energy.upper().str(16),
                pure_two_partition_margin_lower=prime_margin.lower().str(16),
                angular_radial_mixed_block=0,stable_dimensions=5)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--source",type=Path,default=HERE)
    print(json.dumps(certificate(p.parse_args().source),indent=2))
