"""Audit producer envelopes using already acquired independent parent data."""
import json
from pathlib import Path
from flint import arb, ctx

ctx.prec=700
here=Path(__file__).resolve().parent
root=here.parents[1]
mine=json.loads((here/'farey.json').read_text())
producer=json.loads((here.parent/'farey_strip.json').read_text())
old_parent=json.loads((root/'r502/review/parent.json').read_text())
inp=json.loads((root/'r502/review/input.json').read_text())
qc=int(inp['chart_q'])
log10=arb(10).log()
A=arb(3)/4*qc*arb(10)**arb(old_parent['log10_Y'])
C=int(mine['floor_inverse_dstar'])
R=int(mine['sharp_minimum_denominator'])
Nc=2*arb(C).log()-2+C*(A-169)
Nr=R*A-R*(A+1).log()-R*(arb(97)/32*(arb.pi()**2/24)+arb(1)/2+R)
assert Nr>Nc>0 and A>arb(10)**100
assert mine['left']==producer['farey_left']
assert mine['right']==producer['farey_right']
assert mine['mediant']==producer['mediant']
assert mine['dstar']==producer['dstar']
assert mine['rational_exclusion_distance']==producer['uniform_exclusion_distance']
assert mine['rational_exclusion_minimal_K']==producer['minimal_admissible_K']
assert arb(mine['loss']).overlaps(arb(producer['complete_loss']))
values={
 'log10_Astar':A.log()/log10,
 'log10_negative_log_separation_bound':Nc.log()/log10,
 'log10_negative_log_rotation_bound':Nr.log()/log10,
 'rotation_over_cusp_exponent':Nr/Nc}
for key,value in values.items():
    assert value.overlaps(arb(producer[key]))
out={'independent_parent_source':'r502/review/parent.json',
     'new_parent_acquisition':False,
     'envelope_crosschecks':{key:value.str(60) for key,value in values.items()},
     'rotation_strictly_stronger':True,
     'new_uniqueness_claim':False,
     'not_lean_verified':True}
(here/'compare.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
