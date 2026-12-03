"""Separate the marked 684-hop clock from prime 19 at finite zero height."""
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

MODEL_PIN = "dea01a679b0e75338f8f84a88a9c60a84a47ade2"
SOURCE = "ch39-vortex-prime19-finite-zero-bias.py"
MODEL_INPUTS = {SOURCE: "9f468e871ea274a3c00f3f46b99a415a0638f1222b00e8da9becd63fb6240d9b"}
SCALE = 2**17


def enclosure(lower, upper, digits=6):
    unit = 10**digits
    lo = int((lower * unit).lower().floor().fmpz())
    hi = int((upper * unit).upper().ceil().fmpz())
    return [lo, hi]


def main():
    path = Path(__file__).with_name(SOURCE)
    if sha256(path.read_bytes()).hexdigest() != MODEL_INPUTS[SOURCE]:
        raise ValueError("zero-count tail implementation changed")
    fixed = run_path(str(path))
    ctx.prec, ctx.threads = 192, 1
    a = arb(1)/SCALE
    width = 4*a
    theta = {d: (1-arb(d)/1734).acos() for d in (244,724,804)}
    shell = 342*(theta[724]-theta[244])-295*(theta[804]-theta[244])
    prime = arb(19).log()
    assert arb(18).log() < prime-width < prime < prime+width < arb(20).log()
    assert prime < shell-width < shell+width < arb(20).log()
    half = a/2
    assert half.cosh() < 2
    powers = (22, 23)
    low_count = 3573
    zeros = acb.zeta_zeros(1, low_count+1)
    assert arb(4096).zeta_nzeros() == low_count
    assert all(z.real == arb(1)/2 for z in zeros)
    assert 0 < zeros[0].imag and zeros[-2].imag < 4096 < zeros[-1].imag
    assert all(a.imag < b.imag for a, b in zip(zeros, zeros[1:]))
    result = {}
    for name, center in (("prime19",prime),("marked_shell_word",shell)):
        assert (center/2).cosh() < 3
        term = (SCALE*prime/(3*arb(19).sqrt()) if name == "prime19" else arb(0))
        pole = 2*(center/2).cosh()*(half.sinh()/half)**4
        def gamma_multiplier(v):
            return (-v/2).exp() / (1-(-2*v).exp())
        full_low = pole-term-gamma_multiplier(center-width)
        full_high = pole-term-gamma_multiplier(center+width)
        direct = 2*sum(((a*z.imag).sin()/(a*z.imag))**4*(center*z.imag).cos() for z in zeros[:-1])
        assert direct < 0
        rows = {}
        for k in powers:
            # line proven to V=2^40; beyond V allow the full critical strip
            remainder = 2*SCALE**4*(fixed["fourth_moment_tail"](k)
                                      + 48*fixed["fourth_moment_tail"](40))
            error = arb(remainder.numerator)/remainder.denominator
            low, high = full_low-error, full_high+error
            if name == "prime19":
                assert high < -29000
            elif k == 23:
                assert low > 3
            number = arb(2**k).zeta_nzeros().unique_fmpz()
            assert number is not None
            rows[str(2**k)] = {"zeros":int(number), "sum":enclosure(low, high),
                                 "tail":enclosure(error, error)}
        result[name] = {"direct_4096":enclosure(direct,direct),
                        "positive_frequency_prime_power":19 if name == "prime19" else None,
                        "pole":enclosure(pole,pole),"prime_term_magnitude":enclosure(term,term),
                        "cutoffs":rows}
    return {"tail_source":MODEL_PIN,"sinc_scale":SCALE,"frequency_half_width":"1/32768",
            "ordinate_exponent_in_sinc":4,"short_window_count":low_count,
            "interval_endpoint_units":"1e-6", "rows":result}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions must be enabled")
    print(json.dumps(main(), indent=2))
