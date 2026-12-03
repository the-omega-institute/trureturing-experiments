"""Bound a transverse phase width for one fixed rational top input."""
import json
from pathlib import Path
from flint import arb, ctx

HERE=Path(__file__).resolve().parent


def certificate():
    ctx.prec=144
    read=lambda name:json.loads((HERE/(name+".json")).read_bytes())
    radial=read("ch39-prime-two-top-endpoints")
    flow=read("ch39-gauge-parameter-response")
    zero=read("ch39-prime-two-top-uniqueness")
    def join(ends):
        return arb(ends[0]).union(arb(ends[1]))
    top0=join([zero["reference_top_lower"],zero["reference_top_upper"]])
    fitted_rate=join(radial["top_response_per_prime_turn"])
    residual_rate=join(radial["radial_response"])*join([flow["d_log_scale"][k] for k in ("derivative_lo","derivative_hi")])
    target=arb(8621)/10000
    offset=(target-top0)/fitted_rate
    assert -77<offset*10**9<-59
    assert residual_rate>arb("1.75") and residual_rate<arb("2.25")
    width_factor=2/residual_rate
    # Two-sided brackets remain strict for a sufficiently small neighborhood in the two arc clocks.
    lower_face,upper_face=-arb(85)/10**9,-arb(51)/10**9
    face_lo=(lower_face-offset)*residual_rate
    face_hi=(upper_face-offset)*residual_rate
    assert face_lo<arb("-1e-8") and face_hi>arb("1e-8")
    return dict(ordinal=radial["ordinal"],fixed_top="8621/10000",prime_slice_bounds_nanoturns=[-85,-51],
                matched_phase_offset_nanoturns=[(offset*10**9).lower().str(16),(offset*10**9).upper().str(16)],
                reference_residual_rate=[residual_rate.lower().str(16),residual_rate.upper().str(16)],
                reference_local_width_over_tolerance=[width_factor.lower().str(16),width_factor.upper().str(16)],
                reference_face_upper_left=face_lo.upper().str(12),reference_face_lower_right=face_hi.lower().str(12))

if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
