"""Quantitative finite-loop current thresholds for the index-three split flux sector."""
from pathlib import Path
from runpy import run_path
import json
from flint import arb, ctx


def certificate():
    prior=run_path(str(Path(__file__).with_name("ch39-yang-mills-flux-lift-gap.py")))["certificate"]()
    ctx.prec=160
    # In Z^3 there are (2k+1)^3-(2k-1)^3=24 k^2+2 points on a sup shell.
    for k in range(1,25):
        assert (2*k+1)**3-(2*k-1)**3==24*k*k+2
    # With sum k^-2 <= 2 the shell bound is 52, plus the axial singleton.
    slice_upper=53
    rows={}
    for n in (2,3,4,8):
        segment=(arb(4)*slice_upper/(5*n)).sqrt()/(4*arb.pi()**2)
        minimum_nonzero_phase=arb(1)/(2*n*n)
        current=minimum_nonzero_phase/(5*segment)
        noisy=(minimum_nonzero_phase-arb(".001"))/(5*segment)
        rows[n]=dict(energy_strict_upper=prior["examples"][n]["minimum_competing_energy"],
                     one_segment_L2_current_constant_upper=segment.str(18),
                     current_strict_upper_exact_observation=current.str(18),
                     current_strict_upper_at_001_turn_error=noisy.str(18))
    return dict(original_index=3,current="d*_g F in Chern-normalized turns",
                norm="L2 using normalized Haar volume and the five-step inverse metric",
                exact_phase_spacing="1/(2 N^2)",three_dimensional_fourier_slice_upper=slice_upper,
                grids=rows)


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
