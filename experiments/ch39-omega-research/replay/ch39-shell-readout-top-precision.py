"""Propagate bounded clock-return and radius errors to the local matching Yukawa."""
from decimal import Decimal
from pathlib import Path
from flint import arb,ctx
import json

HERE=Path(__file__).resolve().parent


def ceil_six(x):
    exp=Decimal(x.mid().str(12,radius=False)).adjusted()-5
    unit=arb(10)**exp
    return str(Decimal(int((x/unit).upper().ceil().unique_fmpz())).scaleb(exp))


def certificate():
    ctx.prec=160
    inputs=lambda name:json.loads((HERE/name).read_bytes())
    response=inputs("ch39-gauge-parameter-response.json")
    compression=inputs("ch39-effective-angle-top-clock.json")
    rows=inputs("ch39-shell-local-clock-resolution.json")
    xmin=arb(response["log_scale_abs_limit"])
    theta_min,theta_max=map(arb,response["effective_nanoturns"])
    slope=arb(response["d_log_scale"]["derivative_hi"])/(-arb(response["d_top"]["derivative_hi"])*theta_min)
    additive=arb(compression["matched_top_error_upper"])
    radius=slope*theta_max*(2*xmin).exp()
    assert slope<arb(".203") and radius<19 and additive<arb("7e-89")
    results=[]
    for item in rows["groups"]:
        lower=arb(item["lower_moment_change_per_difference_turn"])
        coeff=slope*10**9*xmin.exp()/lower
        results.append(dict(known_scale_closed=item["known_scale_closed"],
                            moment_error_coefficient_upper=ceil_six(coeff)))
    return dict(zero=rows["ordinal"],zero_layer_top_per_effective_nanoturn_upper=ceil_six(slope),
                log_radius_error_coefficient_upper=ceil_six(radius),
                uniform_additive_top_error="7e-89",groups=results)


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
