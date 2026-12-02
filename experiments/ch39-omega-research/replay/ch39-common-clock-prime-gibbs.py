"""Bound the three-prime Gibbs free energy at every accepted common clock phase."""
import json
from pathlib import Path
from runpy import run_path
from flint import acb, arb, ctx

READOUT = run_path(str(Path(__file__).with_name("ch39-common-clock-finite-readout.py")))
BASE = READOUT["BASE"]
PRIMES = (2, 3, 5)


def partition(exponent, omega):
    return (7 * (-exponent.real).exp() + 6 * (-(exponent * omega).real).exp()
            + 6 * (-(exponent * omega.conjugate()).real).exp())


def bounds_for_cases(v, cases, mode):
    lam = arb(1) / 20_000_000
    omega = acb(-arb(1)/2, arb(3).sqrt()/2)
    equal, vertices = [], []
    uniform_bound, equal_bound = ((arb(1)/40_000, arb(1)/151) if mode == "original"
                                  else (arb(1)/500_000, arb(1)/128))
    for k,n,indices in cases:
        gamma = acb.zeta_zero(n).imag
        original_phases = [acb(0,gamma*arb(p).log()).exp() for p in PRIMES]
        for ix in indices:
            lo,hi = (arb(x)/BASE["D"] for x in BASE["WINDOWS"][ix])
            d = lo.union(hi)
            temperature = arb(29)/(21 if ix in (0,3) else 15)
            tau_over_lambda = temperature * lam
            half_angle = arb.pi() * d
            x = 2 * abs(half_angle.sin()) / tau_over_lambda
            reference = 7*x.exp() + 12*(-x/2).exp()
            arm = acb(2*half_angle.sin()**2, -(2*half_angle).sin()) / tau_over_lambda
            if mode == "original":
                phases = original_phases
            else:
                effective_height = (k-d)/v
                phases = [acb(0,effective_height*arb(p).log()).exp() for p in PRIMES]
            average = sum(phases,acb(0))/3
            gap = (reference / partition(arm*average,omega)).log()
            READOUT["require"](gap > equal_bound, f"equal-weight gap unverified at {n},{ix}")
            equal.append((gap,k,n,ix))
            for p,z in zip(PRIMES,phases,strict=True):
                gap = (reference / partition(arm*z,omega)).log()
                READOUT["require"](gap > uniform_bound, f"vertex gap unverified at {n},{ix},{p}")
                vertices.append((gap,k,n,ix,p))
    output = {}
    for label, rows in (("equal_weights",equal),("all_weights",vertices)):
        worst = min(rows,key=lambda row:row[0].lower())
        output[label] = {"boxes":len(rows),"certified_lower_endpoint":worst[0].lower().str(25),
                         "smallest_lower_endpoint_case":list(worst[1:])}
    return output


def certify():
    v, _, intervals = READOUT["calibrations"]()
    by_case = {}
    for low,high,k,n,ix in intervals:
        by_case.setdefault((k,n),[]).append(ix)
    cases = [(k,n,indices) for (k,n),indices in by_case.items()]
    return {mode:bounds_for_cases(v,cases,mode) for mode in ("original","common_rescaling")}


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
