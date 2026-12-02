"""Interval bounds for the Gibbs loss of actual prime clocks in the two-billion Wilson certificate."""
import json
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb,arb,ctx

HERE=Path(__file__).resolve().parent
EVIDENCE=HERE/"ch39-common-clock-zero-certificate.json"
LOW=run_path(str(HERE/"ch39-common-clock-prime-gibbs.py"))
BASE=LOW["BASE"]
PRIMES=LOW["PRIMES"]
EXPECTED_SHA="a334763ee8e0e490e73e00d5942b07a22efcfb23244a0f3fcf73f5734480a622"


def evaluate(case):
    ctx.prec,ctx.threads=192,1
    k,n,j,windows=case
    gamma=acb.zeta_zero(n).imag
    v,ratio=BASE["clocks"]()
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    source_phases=[acb(0,gamma*arb(p).log()).exp() for p in PRIMES]
    rows=[]
    for ix,coverage in windows:
        lo,hi=(arb(i)/BASE["D"] for i in BASE["WINDOWS"][ix])
        d=lo.union(hi)
        T=arb(29)/(21 if ix in (0,3) else 15)
        half=arb.pi()*d
        x=2*abs(half.sin())*20_000_000/T
        reference=7*x.exp()+12*(-x/2).exp()
        arm=acb(2*half.sin()**2,-(2*half).sin())*(20_000_000/T)
        phase_factor=acb(0,1 if lo>0 else -1)*acb(0,half).exp()
        t=(k-d)/v
        shifted=[acb(0,t*arb(p).log()).exp() for p in PRIMES]
        sign = 1 if lo > 0 else -1
        u = abs(d)
        matter_floor = arb("18.2125926048") - arb("0.0000010246")
        normalized_matter = matter_floor*u/(2*arb.pi()/20_000_000*half.cos())
        rotations = [(7,1),(6,omega),(6,omega.conjugate())]
        fixed_slope_arm = -sign*acb(0,1)*acb(0,2*half).exp()/half.cos()
        for mode,phases in (("original",source_phases),("rescaled",shifted)):
            average=sum(phases,acb(0))/3
            if mode == "original":
                for p,z in [(0,average),*zip(PRIMES,phases)]:
                    w = arm*z
                    derivative = fixed_slope_arm*z
                    terms = [(m*(-(omega*w).real).exp(), -(omega*derivative).real) for m,omega in rotations]
                    slope = normalized_matter - sum(a*b for a,b in terms)/sum(a for a,_ in terms)
                    rows.append((mode,"slope_equal" if p==0 else "slope_vertex",slope.lower().str(28),k,n,ix,p))
            equal=(reference/LOW["partition"](arm*average,omega)).log()
            rows.append((mode,"equal",equal.lower().str(28),k,n,ix,0))
            for p,phase in zip(PRIMES,phases,strict=True):
                direct=(reference/LOW["partition"](arm*phase,omega)).log()
                # Keep the positive first Bessel term, with 2 I_1(x) >= x.
                chord=abs(1-phase_factor*phase)
                positive=x*chord**2/(2*reference)
                lower=max(positive.lower(),direct.lower())
                BASE["require"](lower>0,f"unresolved actual prime phase: {n}/{ix}/{p}")
                rows.append((mode,"simplex",lower.str(28),k,n,ix,p))
    return rows


def certify():
    ctx.prec,ctx.threads=192,1
    raw=EVIDENCE.read_bytes()
    BASE["require"](sha256(raw).hexdigest()==EXPECTED_SHA,"incorrect input certificate")
    cert=json.loads(raw)
    cases=[c for row in cert["segments"] for c in row["cases"]]
    BASE["require"](len(cases)==83 and cert["repeatability"]["intervals"]==332,"input scope changed")
    with ProcessPoolExecutor(max_workers=6) as pool:
        entries=[entry for group in pool.map(evaluate,cases) for entry in group]
    report={}
    for mode in ("original","rescaled"):
        report[mode]={}
        kinds = ("equal","simplex","slope_equal","slope_vertex") if mode=="original" else ("equal","simplex")
        for kind in kinds:
            sub=[r for r in entries if r[0]==mode and r[1]==kind]
            best=min(sub,key=lambda r:arb(r[2]).lower())
            lower=arb(best[2]).lower()
            if kind.startswith("slope"):
                if kind == "slope_equal":
                    BASE["require"](lower>arb(1)/100,"equal-weight slope below the proposed bound")
                report[mode][kind]={"evaluated_boxes":len(sub),"lower_bound":best[2],"case":best[3:]}
                continue
            BASE["require"](lower>0,"no positive gap")
            denominator=BASE["integer"]((1/lower).ceil())
            BASE["require"](all(arb(row[2])>arb(1)/denominator for row in sub),"rational bound not certified")
            report[mode][kind]={"positive_reciprocal_denominator":denominator,"evaluated_boxes":len(sub),
                               "smallest_certified_lower":best[2],"winding_ordinal_window_prime":best[3:]}
    return report


if __name__=="__main__":
    print(json.dumps(certify(),indent=2))
