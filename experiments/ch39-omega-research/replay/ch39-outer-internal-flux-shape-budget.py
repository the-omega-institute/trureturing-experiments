"""Compare all internal p-form shear responses with their common radial curvature budget."""
from fractions import Fraction
import json
from pathlib import Path

from flint import arb, ctx

HERE=Path(__file__).resolve().parent


def certify():
    ctx.prec=160
    shape=json.loads((HERE/'ch39-outer-scalar-shape-trace.json').read_bytes())
    base=json.loads((HERE/'ch39-outer-four-form-stable-crossing.json').read_bytes())
    if base['ordinal']!=shape['ordinal']:
        raise ValueError('different gauge vacua')
    cap=arb(base['shell_radial_gain'])+arb(base['scalar_radial_cost_upper'])
    records=[]
    for p in range(5):
        exponent=4+2*p
        penalty=-(exponent-4)*(exponent-12)
        directional=Fraction(p*(4-p),4)
        trace=directional+Fraction(p*(4-p),2)
        assert 16*directional==penalty and 16*trace==3*penalty
        records.append(dict(form_degree=p,einstein_exponent=exponent,radial_cost=penalty,
                            shear_norm_cap=str(directional),shape_trace=str(trace)))
    direction_gap=-arb(shape['four_negative_subspace_upper'])-cap/16
    trace_gap=arb(shape['negative_trace_magnitude_lower'])-3*cap/16
    # Five flat Dirac towers: sum of color times weak dimensions is 15,
    # each bounded by eight free complex scalar kernels in the original units.
    J=arb(shape['diameter'])
    D=80/J**4+80/(3*J**6)
    flat=120*36*(arb(shape['near_inverse_fourth_sum'])+D)/(16*arb(5).sqrt()*arb.pi()**8)
    flat_gap=trace_gap-flat
    if flat_gap<=0:
        raise ArithmeticError('flat comparison trace')
    if not direction_gap>0 or not trace_gap>0:
        raise ArithmeticError('insufficient shear budget not established')
    return dict(ordinal=base['ordinal'],degrees=records,
                radial_budget_upper=cap.upper().str(17),shear_curvature_upper=(cap/16).upper().str(17),
                shear_trace_upper=(3*cap/16).upper().str(17),
                other_sector_subspace_contribution_required=direction_gap.lower().str(17),
                other_sector_trace_contribution_required=trace_gap.lower().str(17),
                residual_trace_with_all_flat_fermions=flat_gap.lower().str(17),
                flat_fermion_trace_upper=flat.upper().str(17))


if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
