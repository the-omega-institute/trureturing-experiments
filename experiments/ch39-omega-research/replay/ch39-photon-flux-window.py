"""Verify integer flux-window inequalities in units pi=g^2=1."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json

MODEL_PIN="d0dc80b1d64ae4c5e37af134d6b5d62f9cc92574"
MODEL_INPUTS={
    "ch39-weak-phase-diagram.md":"b7b99acbf9f8f6bc5542380b7f0b7fd5999bfe84a3edc6ea0a848429bbdf5457",
    "ch39-weak-adjoint-holonomy.md":"6b2f2177445d88a5c25879b315ff176ee7b47badea1bb5ffe43638e9c69db0a5",
}


def endpoints(k,d):
    b=3
    flux=2*d
    lam=k*k/4
    return (flux+k*abs(b-flux))/(2*lam),2*b-flux*(1-1/(k*k))


def main():
    for name,digest in MODEL_INPUTS.items():
        if sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()!=digest:
            raise ValueError(name)
    k=Q(2)
    assert endpoints(k,1)==(2,Q(9,2))
    assert endpoints(k,2)==(3,3)
    for k in [Q(5,4),Q(2),Q(5,2),Q(7)]:
        lam=k*k/4
        for d in range(1,10):
            flux=2*d
            lo,hi=endpoints(k,d)
            if flux>=3:
                assert (lo<hi)==(flux < 6*k/(k+1))
            assert (lo<hi)==(d==1 or (d==2 and k>2))
            for w in [Q(2),Q(5),Q(17,6)]:
                z=3-flux
                lower=9+lam*w*w+z*z-(2*lam*w-flux)**2/(4*lam)
                assert lower-18==flux*(w-6+flux*(1-1/(4*lam)))
    return {"source":MODEL_PIN,"neutral_line_allowed_degrees":[1,2],
            "degree_two_requires":"lambda_H > g^2",
            "lambda_H_equal_g_squared":{"degree":1,
                  "open_w_interval_in_pi_over_g_squared":["2","9/2"],
                  "open_full_middle_phase_in_pi_over_g_squared":["3/2","6"]}}


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(main(),indent=2))
