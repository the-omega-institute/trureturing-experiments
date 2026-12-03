"""Unwrap the two arc readings with one bounded modular computation."""
import json
from pathlib import Path
from flint import arb, ctx

P, Q = -13177425, 97536874
MAX_HEIGHT = 1100000000
K = 72147929


def certificate(source=None):
    ctx.prec = 192
    if source is None:
        source = Path(__file__).with_name("ch39-outer-actual-zero-exact-gauge.json")
    data = json.loads(Path(source).read_bytes())["actual_zeros"]["2852211511"]["arithmetic"]
    assert data["strip_counts"] == [2852211510,2852211511]
    angle = lambda j: (1-arb(j)/1734).acos()
    a = (angle(724)-angle(244))/(2*arb.pi())
    b = (angle(724)-angle(804))/(2*arb.pi())
    r = b/a
    eps = arb(18)/10**10
    assert MAX_HEIGHT*a+1 < K and K+2 < Q
    margin = (arb(1)/2 - K*abs(Q*r-P))/(Q*(1+abs(r)))
    rounding_bound = Q*(1+abs(r))*eps + K*abs(Q*r-P)
    assert rounding_bound < arb(1)/2 and margin > eps
    uhat, dhat = arb(660822441)/10**9, arb(93)/10**9
    residue = int(((Q*(dhat-r*uhat)+arb(1)/2).floor()).unique_fmpz()) % Q
    winding = (pow(P,-1,Q)*residue) % Q
    assert -1 <= winding < K
    radius = eps / a
    hcenter = (winding+uhat)/a
    height = hcenter + (-radius).union(radius)
    endpoints = [arb(str(m))*arb(2)**e for m,e in data["height_dyadics"]]
    truth = endpoints[0].union(endpoints[1])
    assert height.contains(truth)
    assert abs(a*truth-winding-uhat)<eps
    diff = b*truth-dhat
    assert abs(diff-(diff+arb(1)/2).floor())<eps
    rate = arb(2).log()/(2*arb.pi())
    center_phase = hcenter*rate
    center_phase -= center_phase.floor()
    return dict(ordinal=2852211511,max_height=MAX_HEIGHT,p=P,q=Q,error_in_each_arc_turns="18/10000000000",
                rounding_error_bound=rounding_bound.str(14), sufficient_error_ceiling=margin.str(15),
                input_nanoturns=[660822441,93], first_clock_winding=winding,
                height_center=hcenter.str(24),height_radius=radius.str(12),
                prime_two_center_turns=center_phase.str(17),prime_two_radius_turns=(radius*rate).str(12))


if __name__ == "__main__":
    import argparse
    cli = argparse.ArgumentParser()
    cli.add_argument("--source",type=Path)
    print(json.dumps(certificate(cli.parse_args().source),indent=2))
