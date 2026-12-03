"""Anchor the four residual collective Wilson angles to an unordered five-point flavor marker."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import json

HERE=Path(__file__).resolve().parent


def certificate():
    rel=run_path(str(HERE/'ch39-relative-triangle-holonomies.py'))['certify']()
    v=[[int(i==j) for i in range(4)] for j in range(4)]+[[-1]*4]
    w=[[a+b for a,b in zip(v[j],v[(j+1)%5])] for j in range(5)]
    assert [sum(x[i] for x in w) for i in range(4)] == [0]*4
    cols=[Counter(row[i] for row in w) for i in range(4)]
    assert [dict(sorted(c.items())) for c in cols]==[
        {-1:1,0:3,1:1},{-1:2,0:1,1:2},{-1:2,0:1,1:2},{-1:1,0:3,1:1}]
    assert 8*Fraction(5,16)**2-3 < -2
    assert rel['finite_translation_kernel_order']==1 and rel['independent_relative_characters']==36
    assert rel['pivot_rows_zero_based']==[9,8,16,20]
    return dict(markers_in_integer_lifts=w,pivot_indices=rel['pivot_rows_zero_based'],
                coordinate_multiplicities=[list(c[k] for k in (-1,0,1)) for c in cols],
                continuous_flat_angles=40,relative_character_rank=36,
                candidate_translations_after_products=5**4,common_zeroes_after_sine_squares=1,
                nonzero_fifth_root_energy_lower='1/48',fixed_flux_orientation=True,
                stabilized_geometric_and_flat_dimensions=14+40)


if __name__=='__main__':
    print(json.dumps(certificate(),indent=2))
