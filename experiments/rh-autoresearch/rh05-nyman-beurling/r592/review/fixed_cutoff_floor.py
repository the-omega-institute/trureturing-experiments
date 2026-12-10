"""Independent fixed-frequency error-box noncertification of c17 and c18.

This is an obstruction to the specified retained uncertainty box, not a
counterexample for the literal complete source or either original equation.
"""
from __future__ import annotations
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def ob(x):return [x.lower().str(110,more=True),x.upper().str(110,more=True)]
def ck(x,k):assert x,k;COUNT[k]+=1
def main():
 ctx.prec=22000
 src=read(HERE/'independent_acquisition.json');d=read(HERE/'independent_physical.json')
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
 ck(src['input_sha256']==d['input_sha256']==sha(ROOT/'r519/input.json'),'same_unchanged_original_input')
 er={k:arb(v) for k,v in src['error_components'].items()}
 L=er['left'].upper();Rs=er['source'].lower()
 # Both quantities are positive bounds; use the lower endpoint of the fixed
 # numerical frequency-source radius to make the comparison conservative.
 ck(L>0 and Rs>L,'frequency_floor_exceeds_whole_remaining_left_debit')
 finite_mid=arb(src['finite_grid']).mid()
 scale=arb(10)**sm['smooth_floor_places'];smooth_mid=arb(2*int(sm['smooth_floor'])+1)/(2*scale)
 Ymid=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained']).mid()
 yc=Q(int(inp['y_num']),int(inp['y_den']))
 fan=d['stage2794_fan'];rows={}
 for n in (17,18):
  row=fan['samples'][str(n)];cn=Q(int(row['center'][0]),int(row['center'][1]))
  central=smooth_mid-finite_mid+Ymid*ab(cn-yc)
  margin=Rs-(abs(central).upper()+L)
  ck(margin>0,'all_remaining_signed_left_corrections_leave_zero_in_source_box')
  # For every |delta|<=L, |central-delta|<=|central|+L<Rs.
  # Taking the frequency-error coordinate e=delta-central yields F=0.
  # Opposite small perturbations yield both signs, with every other
  # centered error-box coordinate fixed to zero. This is box feasibility.
  ck(central.rad()<arb('1e-6000'),'central_directed_arithmetic_negligible')
  rows[str(n)]={'central':ob(central),'absolute_central_upper':ob(abs(central).upper()),
   'remaining_left_bound':ob(L),'frequency_source_radius_lower':ob(Rs),'strict_uniform_margin':ob(margin),
   'box_zero_feasible_for_every_allowed_signed_left_correction':True,
   'box_both_signs_feasible_for_every_allowed_signed_left_correction':True}
 q=int(fan['q']);cut=Q(int(fan['cut'][0]),int(fan['cut'][1]))
 lo,hi=(Q(int(v[0]),int(v[1])) for v in d['physical']['root_band'])
 wmin=q*q*(lo-cut);wmax=q*q*(hi-cut)
 ck(0<wmin<wmax,'same_positive_ordered_physical_cylinder')
 B=arb(d['physical']['complete_source_gap_consumer']['new_gap'][0]).lower()
 reciprocal_gap_lower=B-2*arb(q).log()+2*ab(wmin).log()
 ck(reciprocal_gap_lower>arb('4.88895018e4070'),'actual_original_pair_already_has_short_reciprocal_chord')
 out={'scope':'independent fixed-K componentwise error-box obstruction only; not a literal source countermodel',
  'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'independent_acquisition.json'),
  'physical_sha256':sha(HERE/'independent_physical.json'),'K_bits':416,'left':25900,
  'samples':rows,'all_other_centered_error_coordinates_may_be_zero_in_box':True,
  'shared_frequency_error_not_independently_resampled_per_child':True,
  'actual_reciprocal_gap':{'log_inverse_width_lower':ob(reciprocal_gap_lower),
   'identity':'Lrec=q^2*Delta/(w1*w2)',
   'bound':'log(1/Lrec)>B-2log(q)+2log(w_min)',
   'original_pair_existence_assumed_for_this_conditional_bound':True},
  'literal_complete_source_countermodel_claimed':False,'original_root_exclusion_claimed':False,
  'necessity_of_cutoff_increase_claimed':False,
  'counts':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'fixed_cutoff_floor.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
