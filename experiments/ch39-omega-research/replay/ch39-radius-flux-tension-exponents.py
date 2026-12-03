"""Exact Einstein-frame scaling of internal form flux and wrapped positive tension."""
from fractions import Fraction
from pathlib import Path
import json
from flint import arb, ctx

HERE = Path(__file__).resolve().parent


def coefficient(s):
    return (s-4)*(s-12)


def certify():
    ctx.prec = 160
    prior=json.loads((HERE/"ch39-universal-prime-angle-radial-gap.json").read_bytes())
    gap=Fraction("5.53284e-15")
    if not arb(prior["normalized_radial_gap_lower"]) > arb(gap.numerator)/gap.denominator:
        raise ArithmeticError("certified deficit")
    flux=[dict(degree=k,exponent=4+2*k,radial_factor=coefficient(4+2*k)) for k in range(5)]
    tension=[dict(wrapped_dimension=k,exponent=8-k,radial_factor=coefficient(8-k)) for k in range(5)]
    if any(row["radial_factor"]>0 for row in (*flux,*tension)):
        raise ArithmeticError("positive spectator source improved the radial bound")
    M0=2*10**16
    threshold=gap*M0**4/coefficient(14)
    if threshold.denominator!=1:
        raise ArithmeticError("expected exact integer lower bound")
    return dict(form_flux=flux,wrapped_tension=tension,deficit_rational=str(gap),
                first_even_power_above_twelve=14,factor_at_fourteen=coefficient(14),
                necessary_M14_energy_GeV4_integer=threshold.numerator)


if __name__=="__main__":
    print(json.dumps(certify(),indent=2))
