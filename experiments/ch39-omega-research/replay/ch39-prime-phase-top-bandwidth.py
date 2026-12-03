"""Lower-bound the harmonic degree of a band-valued top rule in the prime-two phase."""
from pathlib import Path
from flint import arb,ctx
import json

HERE=Path(__file__).resolve().parent


def certificate():
    ctx.prec=160
    read=lambda name:json.loads((HERE/(name+".json")).read_bytes())
    window=read("ch39-prime-two-top-endpoints")
    flow=read("ch39-gauge-parameter-response")
    left,right=arb(-1194)/10**9,arb(224)/10**9
    assert arb(window["lower_exit_nanoturns"][1]) < left*10**9
    assert right*10**9 < arb(window["upper_exit_nanoturns"][0])
    slope=arb(window["top_response_per_prime_turn"][0]).lower()
    c=-arb(flow["d_top"]["derivative_hi"]).upper()
    width=arb("0.86213")-arb("0.86198")
    results=[]
    for label in ("0","1e-12","1e-9","1e-8","1e-7"):
        lip=slope-2*arb(label)/(c*(right-left))
        degree=lip/(arb.pi()*width)
        n=int(degree.lower().ceil().unique_fmpz())
        results.append(dict(residual_tolerance=label,required_lipschitz_lower=lip.lower().str(14),
                            minimum_degree=n))
    return dict(fixed_arc_ordinal=window["ordinal"],phase_subinterval_nanoturns=[-1194,224],
                global_top_range=window["initial_top_band"],bounds=results)

if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
