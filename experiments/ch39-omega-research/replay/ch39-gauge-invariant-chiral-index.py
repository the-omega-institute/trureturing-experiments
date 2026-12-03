"""Decode rank-five harmonic colors from traced half-grid words without line labels."""
from itertools import product
from pathlib import Path
from runpy import run_path
import json
from flint import arb, ctx

def census():
    flux=run_path(str(Path(__file__).with_name("ch39-five-step-orientation-loop.py")))
    reference=flux["split_frame"](flux["SHORT"],flux["LONG"])
    grouped={}
    for line in reference:
        anchor=sum(line)%8
        vector=tuple(a%4 for a in line)
        if anchor not in grouped:
            grouped[anchor]=[0,vector]
        assert grouped[anchor][1]==vector
        grouped[anchor][0]+=1
    assert sorted(v[0] for v in grouped.values())==[1,1,1,2]
    # Counts in the anchor sector and sums of powers of i are Gaussian integers.
    # Verifying saturation at the target scalar for the only possible ranks.
    roots=((1,0),(0,1),(-1,0),(0,-1))
    for rank in (1,2):
        for desired,values in product(range(4),product(range(4),repeat=rank)):
            pair=tuple(sum(roots[z][i] for z in values) for i in (0,1))
            ideal=tuple(rank*a for a in roots[desired])
            assert (pair==ideal)==all(z==desired for z in values)
    exponents=(0,1,2,3,4,-3,-2,-1)
    assert sum(abs(k) for k in exponents)==16
    ctx.prec=160
    c=(arb(4)*53/10).sqrt()/(4*arb.pi()**2)
    measurement=arb("0.001")
    residual=(arb(1)/5-measurement)*arb(5).sqrt()/(28*arb.pi()*c)
    assert residual>arb(".043")
    return dict(grid_subdivision=2,sufficient_nonidentity_words=55,reference_energy=42,
                energy_strict_upper=82,trace_error="0.001",combined_L2_maxwell_residual_strict_upper=residual.str(18),
                inferred_index=3,anchor_residues={str(h):dict(count=row[0],square_exponents=row[1]) for h,row in grouped.items()},
                powers=exponents,mean_worst_word_length=14,field_for_projected_sums="Gaussian integers")

if __name__=="__main__":
    print(json.dumps(census(),indent=2))
