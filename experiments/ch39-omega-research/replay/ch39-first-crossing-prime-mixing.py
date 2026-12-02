"""Verify actual two-prime force brackets across the whole first gauge-crossing box."""
import json
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
MODEL = run_path(str(HERE / "ch39-critical-prime-share.py"))
CLOCK = MODEL["BASE"]
require = CLOCK["require"]
BOX = ("2.230e-9", "2.241e-9")


def folded_slope(d, phase):
    par = MODEL["parameters"](d)
    terms = MODEL["linear_data"](phase, par)
    weights = [m*h.exp() for m,h in zip(MODEL["MULT"],terms[:3])]
    shell = sum(w*v for w,v in zip(weights,terms[3:]))/sum(weights)
    # The imported matter term already uses the lower curvature bound.
    spread = (arb("18.2125926051")+arb("0.0000010246")) - (arb("18.2125926048")-arb("0.0000010246"))
    return par[2].union(par[2]+spread*d/(2*arb.pi()/20_000_000*(arb.pi()*d).cos()))-shell


def certify():
    ctx.prec, ctx.threads = 192, 1
    a,b = map(arb,BOX)
    mesh = [a+(b-a)*j/32 for j in range(33)]
    intervals = [lo.union(hi) for lo,hi in zip(mesh,mesh[1:])]
    v,q = CLOCK["clocks"]()
    pi = arb.pi()
    low = arb("18.2125926048")-arb("0.0000010246")
    require(low-4*pi**2/20_000_000-3*pi**2/(arb(29)/15)>arb("2.89"),"near arc convexity")
    require(low*arb("93.49e-9")/2>2*pi/20_000_000 and arb("0.0081858")*arb("0.00004")>2*pi/20_000_000,"outer restoring comparisons")
    lam = arb(1)/20_000_000
    # The unnormalized radial force is 2*pi*lambda times a Gibbs
    # expectation with individual response magnitude at most one.
    arm = 2*(pi*b).sin()/((arb(29)/15)*lam)
    require(2*pi*lam*(1+arm)/arb("2.89")<arb("1.3e-7"),"dyadic angle error")
    raw = (HERE/"ch39-high-single-prime-search.json").read_bytes()
    require(sha256(raw).hexdigest()==DATA_SHA,"wrong ordinal data")
    witnesses = [p["witness"] for p in json.loads(raw)["parts"] if p["witness"]]
    rows=[]
    for w in witnesses:
        n,k,sign = (w[name] for name in ("ordinal","winding","sign"))
        gamma = acb.zeta_zero(n).imag
        require(sign in (-1,1),"unexpected sign")
        def phase(p):
            return acb(0,sign*gamma*arb(p).log()).exp()
        def force(z):
            parts = [folded_slope(d,z) for d in intervals]
            enclosure = parts[0]
            for part in parts[1:]:
                enclosure = enclosure.union(part)
            return enclosure
        pure_two = force(phase(2))
        require(pure_two < -arb("0.0008"),"prime two margin")
        for other in (3,5,7):
            other_force = force(phase(other))
            if other_force>arb("0.0001"):
                break
        else:
            raise ArithmeticError(f"no second prime at ordinal {n}")
        whole = sign*a.union(b)
        detune = (k-whole)/gamma-v
        wind = CLOCK["integer"]((q*k+arb(1)/2).floor())
        wall = abs(q*(k-whole)-wind)
        require(abs(detune)<arb(2)**-48 and wall<arb(1)/1024,"clock tolerances")
        rows.append(dict(ordinal=n,winding=k,sign=sign,other_prime=other,
                         prime_two_slope_upper=pure_two.upper().str(14),
                         other_slope_lower=other_force.lower().str(14),
                         first_clock_distance=wall.str(14),detuning=detune.str(14)))
    # The following open phase conditions use a coordinate half-width 1e-5
    # around -i and +1 before convex interpolation.
    err = arb(0,arb(1)/100000)
    for d in intervals:
        require(folded_slope(d,acb(err,-1+err)) < -arb("0.0008"),"coherent neighborhood")
        require(folded_slope(d,acb(1+err,err)) > arb("0.01"),"real neighborhood")
    return dict(positive_absolute_angle_box=BOX,temperature="29/15",rows=rows)


DATA_SHA = "ee65fbfc2f77615b6420e20558d2051d17717260c40c43a36b9ebe4a511eea00"
if __name__=="__main__":
    print(json.dumps(certify(),indent=2))
