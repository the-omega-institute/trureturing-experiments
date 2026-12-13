"""Exact same-compression phase bounds at reciprocal factors about a center."""
from fractions import Fraction as Q
from inspect import getsource
from runpy import run_path
from pathlib import Path

root = Path(__file__).resolve().parent
base = run_path(str(root / "multiscale.py"))
namespace = dict(base["namespace"])
sqrt_floor = namespace["sqrt_floor"]
factors = tuple(1 + h for h in map(Q, (
    "1/8192", "1/4096", "1/2048", "1/1024", "1/512", "1/256",
    "1/128", "1/64", "1/32", "1/16", "1/8", "1/4")))
steps = base["DERIVATIVE_STEPS"]


def reciprocal_envelopes(n, _half_widths, upper_B, lower_B, rho, root_floor):
    pairs = ((1/n, n), *((n/r, n*r) for r in factors))
    for s_minus, s_plus in pairs:
        hm, hp = n - s_minus, s_plus - n
        gap = hm + hp
        wm = (1+s_plus) / root_floor(2*s_minus)
        wp = (1+s_minus) / root_floor(2*s_plus)
        assert wm >= wp > 0 and hm > 0 and hp >= 0
        const = (wm + wp) / gap
        offset = upper_B * (wm*hm**2 + wp*hp**2) / gap
        signed = (wp*hp-wm*hm) / gap
        for k in steps:
            assert 0 < k < n
            yield const + abs(signed)/k, offset + abs(signed)*upper_B*k
        # The actual m_0 bounds the same derivative from below.
        if signed <= 0:
            slope = const + signed/n
            intercept = offset - signed*((1-rho)/n - n*lower_B)
            assert slope > 0 and intercept >= 0
            yield slope, intercept


namespace["outer_envelopes"] = reciprocal_envelopes
exec(compile(getsource(base["original"]["certify"]), "<reciprocal phase cover>", "exec"), namespace)
certify = namespace["certify"]


def reciprocal_control(rho, deficit, n):
    evaluated = namespace["tile"]
    matches = []

    def compared(rho, n, box, phase_square, coupled):
        outcome = evaluated(rho, n, box, phase_square, coupled)
        if outcome and outcome[0] == "refined signed":
            if evaluated(rho, n, box, phase_square, False) is None:
                matches.append((box, outcome[1]))
        return outcome

    namespace["tile"] = compared
    try:
        certify.cache_clear()
        report = certify(rho, deficit, (n,), depth_limit=36)
    finally:
        namespace["tile"] = evaluated
    assert report["ceiling"] < 0 and matches
    return report, matches


if __name__ == "__main__":
    import sys
    for data in sys.argv[1:]:
        u,d,n = map(Q, data.split(":"))
        report = certify(u,d,(n,),depth_limit=36)
        print(data,{k:v for k,v in report.items() if k not in {"ceiling", "minimum_denominator", "minimum_norm_guard"}},flush=True)
