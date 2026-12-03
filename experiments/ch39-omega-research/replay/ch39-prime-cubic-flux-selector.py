"""Finite prime-19 cubic Landau trace from all positive zeta zeros below 2048."""
from pathlib import Path
from hashlib import sha256
import json
from flint import acb,arb,ctx

MODEL_PIN = "fdbd16753e1e9105a4f1e15dc75e100dd030c725"
MODEL_INPUTS = {
    "ch39-vortex-flux-selection.md":"cb3ca49a5b7c55635364e8226ddfeccc497ae0398bc4606a08d862254cd3c69c",
    "ch39-vortex-zeta-holonomy.md":"bd8d5234c055fcec371095e09c6a6eb7aa4e51c2b553780b8eb8676f198162f6",
}


def bounds(x,places=9):
    scale=10**places
    lo=int((x*scale).lower().floor().fmpz())
    hi=int((x*scale).upper().ceil().fmpz())
    return [lo,hi]


def main():
    for name,digest in MODEL_INPUTS.items():
        if sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()!=digest:
            raise ValueError(name)
    ctx.prec=160
    height=2048
    number=1561
    assert arb(height).zeta_nzeros()==number
    zeros=acb.zeta_zeros(1,number+1)
    half=arb(1)/2
    assert all(z.real==half for z in zeros)
    assert 0<zeros[0].imag and all(a.imag<b.imag for a,b in zip(zeros,zeros[1:]))
    assert zeros[-2].imag<height<zeros[-1].imag
    theta=arb(19).log()
    sums={1:acb(0),3:acb(0)}
    for zero in zeros[:-1]:
        phase=acb(0,-theta*zero.imag).exp()
        sums[1]+=phase
        sums[3]+=phase**3
    rows={}
    for flux in [1,3]:
        attenuation=(-3*arb.pi()/(2*flux)).exp()
        sample=sums[3//flux]
        rows[flux]={"marked":2*attenuation*sample.real/height,
                    "relaxed":-2*attenuation*abs(sample)/height}
    out={}
    for choice in ["marked","relaxed"]:
        one,three=(rows[k][choice] for k in [1,3])
        assert three<one<0
        coupling=18/(one-three)
        assert coupling>9/(-three)
        out[choice]={"flux_1":bounds(one),"flux_3":bounds(three),
                     "minimum_coupling_open":bounds(coupling,6)}
    return {"source":MODEL_PIN,"prime":19,"height":height,"positive_zeros":number,
            "periodic_spin":True,"signed_trace_integer_endpoints_in_units":"1e-9",
            "coupling_integer_endpoints_in_units":"1e-6","finite":out,
            "all_other_positive_fluxes":"identically zero",
            "asymptotic_absolute_trace_ratio_flux3_to_flux1":"19 exp(pi)"}


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(main(),indent=2))
