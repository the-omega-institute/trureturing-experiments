"""Constants for partial summation of Schoenfeld's RH error in the original Wilson force."""
from flint import arb,ctx
import json


def certify():
    ctx.prec=192
    cutoff=arb(10)**27
    root=cutoff.sqrt()
    log_cutoff=cutoff.log()
    height=2_000_000_000
    if not (root>2657 and log_cutoff>4):
        raise ArithmeticError("Schoenfeld threshold or monotonicity failed")
    smooth=(1+2/root+4/log_cutoff)/(1+arb(14)**2).sqrt()
    tail=(1+height)*log_cutoff**2/(4*arb.pi()*root)
    lower=1-1/root-log_cutoff**2/(4*arb.pi()*root)
    if not lower>0:
        raise ArithmeticError("normalized lower prime count failed")
    coherence=(smooth+log_cutoff/root+tail)/lower
    low_angle=arb(2281899)/10**15
    high_angle=arb(6790273)/10**15
    matter=(arb("18.2125926048")-arb("0.0000010246"))*low_angle*20_000_000/(2*arb.pi())
    force=matter-coherence/(arb.pi()*high_angle).cos()
    if not (coherence < arb("0.095284") and force>arb("0.037")):
        raise ArithmeticError("insufficient phase cancellation")
    return {"cutoff_lower_power_of_ten":27,"height_interval":[14,height],
            "phase_modulus_upper":coherence.str(24),"normalized_force_lower":force.str(24)}


if __name__=="__main__":
    print(json.dumps(certify(),indent=2))
