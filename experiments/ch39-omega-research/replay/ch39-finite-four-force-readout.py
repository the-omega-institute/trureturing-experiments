"""Bound the five residual forces and Hessian at the actual zero using rational action coefficients."""
import json
from fractions import Fraction
from pathlib import Path

from flint import arb,ctx

HERE=Path(__file__).resolve().parent


def certify():
    ctx.prec=160
    original=json.loads((HERE/'ch39-outer-four-wilson-vacuum.json').read_bytes())
    radius=json.loads((HERE/'ch39-outer-four-form-stable-crossing.json').read_bytes())
    residue=json.loads((HERE/'ch39-finite-residue-prime-vacuum.json').read_bytes())
    if not original['ordinal']==radius['ordinal']==residue['ordinal']:
        raise ValueError('incompatible witnesses')
    d=arb(radius['angle_nanoturns'])/10**9
    offset=arb(1)/2-2*d
    dd=arb(2)**-45
    dg=arb(2)**-61
    da=arb(2)**-73
    g=arb(original['coordinate_gradient_cap'])
    residual=dg+2*dd/(offset-2*dd)*(g+dg)+4*257*offset*da
    # Each unrounded coefficient equals (F + 2 eps.beta/256)/(8 offset).
    # Errors in F and in each beta are <= 2dg and dg respectively.
    amin=arb(original['each_strength_lower'])
    true_numer=8*offset*amin
    min_rounded=(true_numer-(2+arb(6)/256)*dg)/(8*(offset+2*dd))-da
    mixed=arb(original['mixed_dual_norm_cap'])
    angular=arb(original['angular_block_min'])
    baseline=arb(residue['full_radial_schur_lower'])
    extra_mixed=24*residual  # 12 * norm_2 of four bounded components
    lower=baseline-64*dg-(2*mixed*extra_mixed+extra_mixed**2)/angular
    assert 0<min_rounded and residual<arb('1e-18') and lower>arb('1e-14')
    assert Fraction(1,2**51) < Fraction(1,10**15)
    return dict(ordinal=original['ordinal'],angle_fractional_bits=44,
                four_force_fractional_bits=60,flux_strength_fractional_bits=72,
                energy_and_scale_derivative_fractional_bits=60,nonnegative_target_and_b='2^-51',
                each_flux_strength_lower=min_rounded.lower().str(17),
                each_angular_force_residual_upper=residual.upper().str(17),
                radial_force_and_energy_error_upper=dg.upper().str(17),
                radial_schur_at_actual_point_lower=lower.lower().str(17))

if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
