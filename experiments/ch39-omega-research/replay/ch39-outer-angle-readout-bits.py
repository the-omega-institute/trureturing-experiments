"""Certify the finite residual readout budget on the positive outer angle band."""
from fractions import Fraction
import json
from pathlib import Path

from flint import arb,ctx

HERE=Path(__file__).resolve().parent


def certify():
    ctx.prec=144
    feedback=json.loads((HERE/'ch39-outer-phase-feedback-density.json').read_bytes())
    lo,hi=(arb(a)/10**9 for a in feedback['angle_nanoturns'])
    width=hi-lo
    lower=arb(feedback['pure_prime_angular_stiffness_lower'])
    tol=arb('1e-18')
    t=2*arb.pi()
    lam=arb(1)/20000000
    # The sum of the four strengths at a calibrated midpoint is F/(2 offset).
    F=arb('33.888472')*hi+t*lam
    summed=F/(2*(arb(1)/2-2*hi))
    upper=arb('33.888472')+t**2*lam+4*summed
    need=lower*width/(2*tol)
    sufficient=upper*width/(2*tol)
    if not (2**25<need<2**26 and 2**28<sufficient<2**29):
        raise ArithmeticError('bit thresholds')
    return dict(positive_angle_band_nanoturns=['93.405','93.423'],tolerance='1e-18',
                codewords_necessary_lower=need.lower().str(18),
                fixed_midpoint_short_line_curvature_upper=upper.upper().str(17),
                lower_bound_bits=26,sufficient_equispaced_bits=29,
                worst_29_bit_angular_force_upper=(upper*width/(2*2**29)).upper().str(17),
                missing_fraction_with_25_bits_lower=(1-2**25/need).lower().str(17))

if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
