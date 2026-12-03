"""Compare angular energies and both clock errors at actual zero indices."""
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
TARGETS = (4677296508,5172506638,5223964525)
RADIUS = "12.29e-9"


def certify():
    ctx.prec,ctx.threads = 160,1
    energy = run_path(str(HERE/"ch39-label-budget-energy.py"))["energy"]
    clock = run_path(str(HERE/"ch39-common-clock-height-two-billion.py"))
    cases = json.loads((HERE/"ch39-common-clock-zero-certificate.json").read_bytes())
    hits = json.loads((HERE/"ch39-equal-prefix-common-input-census.json").read_bytes())["observations"]
    v,q = clock["clocks"]()
    radius = arb(RADIUS)
    if not 2*arb.pi()/(20000000*19*arb("1.3457")) < radius:
        raise ArithmeticError("uniform angle enclosure")
    def clock_errors(n,k,angles):
        g=acb.zeta_zero(n).imag
        j=clock["integer"]((q*k+arb(1)/2).floor())
        first = abs(q*(k-angles)-j)
        if not first < arb(1)/2:
            raise ValueError("clock nearest integer")
        return first,abs((k-angles)/g-v)
    targets = {}
    for r in hits:
        n=r["ordinal"]
        a,b=r["angle_ticks"]
        angle=r["sign"]*arb(a).union(arb(b))/r["ticks_per_turn"]
        e,_=energy(n,{int(p):w for p,w in r["weights"].items()})
        targets[n]=(e,*clock_errors(n,r["winding"],angle))
    if set(targets)!=set(TARGETS):
        raise ArithmeticError("target census")
    wordset=sorted({(r[1],r[0]) for s in cases["segments"] for r in s["cases"]})
    n,k=3485129958,10734020
    if (n,k) not in wordset or not acb.zeta_zero(n).imag < 2000000000:
        raise ArithmeticError("catalogue witness")
    first,detune=clock_errors(n,k,arb(0,radius))
    e,_=energy(n,{2:1,3:1})
    chosen={}
    for i in TARGETS:
        delta=[a-b for a,b in zip(targets[i],(e,first,detune))]
        if not all(d>0 for d in delta) or n>=i:
            raise ArithmeticError("strict coordinate dominance")
        chosen[str(i)] = dict(gap_lower=[x.lower().str(16) for x in delta])
    return dict(absolute_angle_bound_turns=RADIUS,ordinal=n,winding=k,primes=[2,3],
                minimum_energy=e.str(16),first_clock_upper=first.upper().str(16),
                speed_error_upper=detune.upper().str(16),dominated_targets=chosen)



if __name__=="__main__":
    print(json.dumps(certify(),indent=2))
