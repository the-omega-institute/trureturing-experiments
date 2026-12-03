"""Compare positive flux free energies at a fixed smoothed actual-zero cutoff."""
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
TAIL_SOURCE = "ch39-vortex-prime19-finite-zero-bias.py"
MODEL_INPUTS = {
    TAIL_SOURCE: "9f468e871ea274a3c00f3f46b99a415a0638f1222b00e8da9becd63fb6240d9b",
    "ch39-prime-cubic-flux-selector.json": "70c2ee882f43e54413642c8599874b32c9697148205c7bd6df4b8d6ad4af7f70",
}
HEIGHT = 2**23
SCALE = 2**17


def enclose(x, exponent):
    y = x * 10**exponent
    return [int(y.lower().floor().fmpz()), int(y.upper().ceil().fmpz())]


def main():
    here = Path(__file__).resolve().parent
    for name, digest in MODEL_INPUTS.items():
        if sha256((here / name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    ctx.prec, ctx.threads = 192, 1
    tail = run_path(str(here / TAIL_SOURCE))["fourth_moment_tail"]
    remainder = 2*SCALE**4*(tail(23)+16*83*tail(40))
    err = arb(remainder.numerator)/remainder.denominator
    assert err < 1 and arb(HEIGHT).zeta_nzeros() == 17495678
    a = arb(1)/SCALE
    half_width = 4*a
    pole_factor = ((a/2).sinh()/(a/2))**4
    theta = {d:(1-arb(d)/1734).acos() for d in (244,724,804)}
    word = 342*(theta[724]-theta[244])-295*(theta[804]-theta[244])
    prime = arb(19).log()
    out = {}
    for name, freq in (("prime", prime), ("shell", word)):
        readouts, data = {}, {}
        for n in (1,3):
            harmonic = 3//n
            power = 19**harmonic
            center = harmonic*freq
            left, right = center-half_width, center+half_width
            if name == "prime":
                assert arb(power-1).log() < left < arb(power).log() < right < arb(power+1).log()
                magnitude = prime*SCALE/(3*arb(power).sqrt())
            else:
                assert arb(power).log() < left < right < arb(power+1).log()
                magnitude = arb(0)
            assert (center/2).cosh() < 83 and (a/2).cosh() < 2
            def gamma_factor(v):
                return (-v/2).exp()/(1-(-2*v).exp())
            base = 2*(center/2).cosh()*pole_factor - magnitude
            raw = (base-gamma_factor(left)-err).union(base-gamma_factor(right)+err)
            val = (-3*arb.pi()/(2*n)).exp()*raw/HEIGHT
            readouts[n]=val
            data[n]={"source_atom":power if name=="prime" else None,
                     "raw_sum_times_1e6":enclose(raw,6),
                     "normalized_readout_times_1e12":enclose(val,12)}
        one, three = readouts[1], readouts[3]
        if name == "prime":
            assert three < one < 0
            threshold = 18/(one-three)
            assert threshold > 9/(-three)
            out[name]={"flux":data,"threshold_times_1000":enclose(threshold,3)}
        else:
            assert one > 0 and three > 0
            out[name]={"flux":data,"strict_dominating_sector_for_N3":2}
    return {"inputs":MODEL_PIN,"sinc_scale":SCALE,"cutoff":HEIGHT,"zero_count":17495678,
            "two_sided_tail_times_1e6":enclose(err,6),"marked_results":out}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions must be enabled")
    print(json.dumps(main(),indent=2))
