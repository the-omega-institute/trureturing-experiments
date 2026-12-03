"""Verify selection over the whole integer flux lattice at the stable outer gauge crossing."""
from pathlib import Path
import json

from flint import arb,ctx

HERE=Path(__file__).resolve().parent


def certify():
    ctx.prec,ctx.threads=160,1
    data=json.loads((HERE/"ch39-outer-four-form-stable-crossing.json").read_bytes())
    primes=json.loads((HERE/"ch39-outer-four-form-prime-selection.json").read_bytes())
    if data["ordinal"] != primes["ordinal"] or primes["unique_prior"]!={"2":1}:
        raise ArithmeticError("matched angle and prior")
    d=arb(data["angle_nanoturns"])/10**9
    pi=arb.pi()
    sin,cos=(2*pi*d).sin(),(2*pi*d).cos()
    if not arb(0)<sin<arb(1)/2:
        raise ArithmeticError("integer minimizer")
    old=arb(data["dressed_strength_interval"][0]).union(arb(data["dressed_strength_interval"][1]))
    strength=old*(1-sin)/(arb(1)/2-sin)
    # Both fitted strengths cancel the same bare angular derivative at q=1.
    # Comparing angular curvatures leaves only (A_half-A_zero)*(2*pi*cos)^2.
    increase=old/(1-2*sin)*(2*pi*cos)**2
    charge_gap=strength*sin
    hxx=arb(data["radial_diagonal_lower"])
    determinant=arb(data["determinant_lower"])+hxx*increase
    if not min(strength,charge_gap,increase,determinant)>0:
        raise ArithmeticError("stability after branch minimization")
    return dict(ordinal=data["ordinal"],offset="1/2",selected_charge=1,
                strength_interval=[strength.lower().str(18),strength.upper().str(18)],
                all_other_charges_gap_lower=charge_gap.lower().str(18),
                angular_curvature_improvement_lower=increase.lower().str(18),
                determinant_lower=determinant.lower().str(18),selected_prime=2,
                other_equal_prefix_gap_lower=primes["other_prefix_energy_gap_lower"])


if __name__=="__main__":
    print(json.dumps(certify(),indent=2))
