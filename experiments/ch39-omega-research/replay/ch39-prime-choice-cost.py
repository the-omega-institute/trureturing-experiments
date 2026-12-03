"""Enclose the competition between all prime channels with an additive label cost."""
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
MODEL = run_path(str(HERE / "ch39-free-prime-vacuum-saturation.py"))
require = MODEL["require"]


def optimal_energy():
    """The positive radial envelope also covers the negative arc by conjugation."""
    temp, lam = arb(29)/15, arb(1)/20_000_000
    r, pi = arb("2.281900e-9"), arb.pi()
    a = 2*(pi*r).sin()/(temp*lam)
    light, heavy = 7*a.exp(), 12*(-a/2).exp()
    curvature = arb("18.2125915802").union(arb("18.2125936297"))
    value = curvature*r*r/2-temp*lam**2*((light+heavy)/19).log()
    slope = curvature*r-2*pi*lam*(pi*r).cos()*(light-heavy/2)/(light+heavy)
    require(curvature.lower()-9*pi*pi/(4*temp)>arb("6.7"), "envelope curvature")
    return (value-abs(slope)**2/arb("13.4")).lower().union(value.upper())


def ends(value):
    return [value.lower().str(17), value.upper().str(17)]


def certify():
    ctx.prec, ctx.threads = 192, 1
    tau = (arb(29)/15)/20_000_000**2
    e_opt = optimal_energy()
    n = 11_896_671_922
    gamma = acb.zeta_zero(n).imag
    energies = {}
    for p in range(2,128):
        if any(p%j==0 for j in range(2,isqrt(p)+1)):
            continue
        z = acb(0, gamma*arb(p).log()).exp()
        low, high = MODEL["energy_bracket"](z)
        energies[p] = low.union(high)
    e2, e83, e107 = (energies[p] for p in (2,83,107))
    benefit = e2-e107
    kstar = benefit/(tau*(arb(107)/2).log())
    require(arb("0.0000289600")<kstar<arb("0.0000289606"),"log cost threshold")
    require(all(energies[p]>e2 for p in energies if 2<p<107 and p!=83),"early channels")
    require(e107<e83<e2 and all(energies[p]>e107 for p in energies if p>107),
            "comparison through 127")

    # Also covers every finite blocklength b, since its cost in bits lies
    # between floor(log2(p))-1 and log2(p/2), inclusive.
    bits107=(arb(107)/2).log()/arb(2).log()
    beta_floor=benefit.lower()/(tau*bits107)
    require((e2-e83).upper()/(tau*5)<beta_floor,"prime 83 cost ratio")
    require((e2-e_opt).upper()/(tau*6)<beta_floor,"tail above 127")
    bit_rows=[]
    for b in (1,2,8,64):
        charge=arb((107**b).bit_length()-1-b)/b
        bit_rows.append(dict(blocklength=b,cost_107=charge.str(12),threshold=ends(benefit/(tau*charge))))

    # Every pure phase whose minimum occurs in the first crossing box has
    # energy strictly above this level, by the previously sealed circle cover.
    sat=json.loads((HERE/"ch39-free-prime-vacuum-saturation.json").read_bytes())
    level=arb(sat["energy_bounds"][-1]["minimum_upper"])
    require(sat["energy_bounds"][-1]["prime"]==83 and
            MODEL["exclude_stationary_energies"](level.upper())["higher_energy_leaves"]>0,
            "stationary energy floor")
    require(energies[107]<level and MODEL["energy_bracket"](acb(0,gamma*arb(83).log()).exp())[1]<=level.upper(),
            "competitor phase levels")
    arc=arb(MODEL["competitor_arc"](level.lower())["energy_upper"])
    low_cost_cap=(level-arc)/(tau*(arb(10)**31/2).log())
    require(low_cost_cap>arb("0.00000021"),"penalized RH competition")
    universal=-e_opt/(tau*(arb(3)/2).log())
    require(arb("0.00951")<universal<arb("0.00952"),"sharp fixed-background coefficient")
    return dict(ordinal=n,energy_envelope=ends(e_opt),prime_two_threshold_nats=ends(kstar),
                block_thresholds_bits=bit_rows,universal_threshold_nats=ends(universal),
                sufficient_RH_exclusion_cost="0.00000021",
                pure_energies={str(p):ends(e) for p,e in energies.items()})


if __name__=="__main__":
    print(json.dumps(certify(),indent=2))
