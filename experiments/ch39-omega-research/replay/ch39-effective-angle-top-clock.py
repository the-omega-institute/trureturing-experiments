"""Bound the matching-top error from using only the zero-layer effective angle."""
from contextlib import redirect_stdout
from pathlib import Path
from runpy import run_path
import argparse,json,sys
from flint import arb,ctx

HERE=Path(__file__).resolve().parent


def certificate(source):
    ctx.prec=160
    data=json.loads((HERE/"ch39-gauge-parameter-response.json").read_bytes())
    old=run_path(str(source/"ch39-outer-zeros-shared-low-energy-inputs.py"))
    outer=old["load"](old["OUTER"])
    code=run_path(str(outer["source"](outer["FLOW"])))
    with redirect_stdout(sys.stderr):
        flow,fixed=code["setup"]()
    _,meta=old["tail_bounds"](flow,fixed)
    row_norm=max(meta["gauge_row_heat_coefficient_norm_upper"])
    assert row_norm <= 3
    box=old["box"]
    effective=box(*data["effective_nanoturns"])
    tmin,tmax=arb("26.902"),arb("26.904")
    for group in ("d_log_scale","d_top"):
        root=arb(data[group]["root_time"])
        assert tmin+arb(".0001")<root<tmax-arb(".0001")
    masses=[q[0] for q in old["mass_data"](flow,effective)]
    weights,=flow.weights(tmin.union(tmax),masses,0)
    inverse=box("0",".1")
    rates=[flow.c[i]*box("0","1")-sum(w*(b+sum(m*inverse for m in row))
                                  for w,(b,row) in zip(weights,flow.coeffs[i])) for i in (3,4)]
    assert rates[0]<arb("-.5") and abs(rates[1]/rates[0])<2
    a=(arb(2*10**13)*(-tmax-arb(data["log_scale_abs_limit"])).exp())**2
    gap=arb(".11999")
    shift=6*arb(2).sqrt()*effective.upper()*arb(data["log_scale_abs_limit"]).exp()/10**9
    assert (arb(".12").sqrt()-shift)**2 > gap and (1-shift)**2 > arb(".99")
    small=(-arb(".99")*a).exp()
    tail=row_norm*(8*small*(1+small*small)/(1-small)**4+arb("4.1")*(-gap*(a-5)).exp())
    L=arb(".251")
    discrepancy=tail/(2*gap*a-L)
    error=3*discrepancy
    slope=-arb(data["d_top"]["derivative_hi"]).upper()
    assert slope>arb(".021215")
    assert error/slope<arb("7e-89")
    # The stored enclosures include the zero layer itself (all perturbation
    # intervals are centred at zero). At fixed physical d the zero-layer
    # x-derivative is theta times its derivative in the effective nanoturn angle.
    truncated_angle_slope=arb(data["d_log_scale"]["derivative_lo"]).lower()/effective.upper()
    separation=arb(".002")*truncated_angle_slope-2*error
    assert separation>arb("8.58e-6")
    return dict(projected_tail_coefficient_upper=row_norm,
                fixed_top_residual_difference_lower_at_002_nanoturn=separation.lower().str(16),
                effective_angle_nanoturns=data["effective_nanoturns"],heat_parameter_lower=a.lower().str(16),
                root_time_window=["26.902","26.904"],state_error_upper=discrepancy.upper().str(16),
                residual_error_upper=error.upper().str(16),matched_top_error_upper=(error/slope).upper().str(16),
                fixed_top_constant_range=["0.86198","0.86213"])

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--source",type=Path,default=HERE)
    print(json.dumps(certificate(p.parse_args().source),indent=2))
