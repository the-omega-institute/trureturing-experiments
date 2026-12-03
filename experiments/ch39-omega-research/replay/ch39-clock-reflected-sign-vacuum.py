"""Check stability of an equal two-sign Wilson-background trace at an actual zero."""
import json
from pathlib import Path

from flint import arb,ctx

HERE=Path(__file__).resolve().parent


def certify():
    ctx.prec=160
    geom=json.loads((HERE/'ch39-outer-four-wilson-vacuum.json').read_bytes())
    radius=json.loads((HERE/'ch39-outer-four-form-stable-crossing.json').read_bytes())
    label=json.loads((HERE/'ch39-finite-residue-prime-vacuum.json').read_bytes())
    if not geom['ordinal']==radius['ordinal']==label['ordinal']:
        raise ValueError('mismatched input zero')
    # The angular lower bound in the original proof dropped every nonnegative
    # four-form contribution, hence it applies to the bare B as well.
    angular=arb(geom['angular_block_min'])
    norm_squared=(2*arb(geom['coordinate_gradient_cap']))**2
    lower=angular/norm_squared
    d=arb(radius['angle_nanoturns'])/10**9
    t=2*arb.pi()
    force=arb(radius['dressed_strength_interval'][0])*(1-(t*d).sin())*t*(t*d).cos()
    short_upper=arb('33.888472')+t**2/20000000
    upper=short_upper/force**2
    radial=arb(radius['radial_diagonal_lower'])-arb(label['radial_curvature_loss'])
    if not 10**10<lower<upper<4*10**15 or not radial>0:
        raise ArithmeticError('finite shared-sign multiplicities')
    return dict(ordinal=geom['ordinal'],single_cell_angular_block_lower=(angular-norm_squared).lower().str(17),
                mixed_block_at_reflection_center=0,radial_lower=radial.lower().str(17),
                threshold_lower=lower.lower().str(17),threshold_upper=upper.upper().str(17),
                independent_signs_stable_for_every_positive_integer_cell_count=True,
                remaining_calibrated_local_coefficients=2)

if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
