"""Exact original-cutoff geometry and independently computed source comparison.

Finite checks do not establish original-root existence, infinite supplier
realization or Lean acceptance. Requires Python >=3.12 and python-flint.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNTS=Counter()

def ck(ok,key):
    assert ok,key
    COUNTS[key]+=1
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def exact_cutoff():
    c=read('r611/native_child.json')['centers'][-1]
    q,q0=int(c['q']),int(c['qprev'])
    u0=int(Q(*map(int,c['r']))*q);u1=(u0*q0+1)//q
    D3,D2=107*q+22*q0,73*q+15*q0
    P3,P2=107*u0+22*u1,73*u0+15*u1
    B=5*q+q0;H=Q(34*q+7*q0,B)
    for i in range(1,18):
      for j in range(i+1,19):
        vl=Q(14789,10000)+Q(i,20000)
        vh=Q(14789,10000)+Q(j,20000)
        xl=Q(P3*vl+P2,D3*vl+D2)
        xr=Q(P3*vh+P2,D3*vh+D2)
        gap=xr-xl
        ck(gap>0 and vh-vl==gap*(D3*vl+D2)*(D3*vh+D2),
           'exact_physical_gap_positive_with_full_denominators')
        N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
        ck(Q(1,2)<=N*gap<1,'literal_original_N_not_returned_gap_cutoff')
        Al=(1+3*H)*vl+1+2*H
        Ah=(1+3*H)*vh+1+2*H
        ck(Q(1,4*N*(vh-vl))==Q(1,4*N*gap*B*B*Al*Ah),
           'literal_N_returned_tail_preserves_full_physical_gap')

def crosscheck():
    ctx.prec=60000
    own=read('r636/refined_source.json')
    rev=read('r636/review/independent_right.json')
    old=read('r634/refined_source.json')
    level=read('r636/fixed_parent_level.json')
    rs=rev['source']
    ck(rev['program_sha256']==sha(ROOT/'r636/review/independent_right.py'),
       'independent_program_hash_matches_saved_output')
    ck(own['program_sha256']==sha(ROOT/'r636/mixed_right_recovery.py'),
       'owner_program_hash_matches_saved_output')
    rmap={(x['stage'],x['j']):arb(x['value']) for x in rs['selected_nodes']}
    for x in own['selected_nodes']:
        got=arb(x['value']);want=rmap[(x['stage'],x['j'])]
        ck(got.overlaps(want),'owner_paired_row_overlaps_independent_seven_jet_row')
        ck(abs(got-want)<arb('1e-500'),'native_row_difference_below_explicit_tolerance')
    ck(len(rmap)==70==own['nodes'],'all_seventy_native_rows_compared')
    for key in ['correction','finite_grid','analytic_radius','complete_source']:
        ck(arb(own[key]).overlaps(arb(rs[key])),
           'independent_complete_source_and_signed_correction_match')
    for key in rs['error_components']:
        ck(arb(own['error_components'][key]).overlaps(arb(rs['error_components'][key])),
           'all_fifteen_independent_debits_match')
        if key not in rs['parts']:
            ck(own['error_components'][key]==rs['error_components'][key]==old['error_components'][key],
               'all_twelve_untargeted_debits_byte_exact')
    for key in rs['tail_data']:
        a=rs['tail_data'][key];b=own['stages'][key]
        ck((a['old_endpoint'],a['new_endpoint'])==(b['old_last_j'],b['last_j']),
           'actual_last_acquired_and_minimal_new_endpoints_match')
        ck(abs(arb(rs['parts'][key]))+arb(a['new_debit'])<arb(old['error_components'][key]),
           'signed_acquisition_and_complete_tail_fit_old_debit')
    for label,other in [('level_bounds','level_bounds'),('V_strip','new_V_band'),
                        ('native_w_strip','original_native_w_band')]:
        for a,b in zip(level[label],rev['consumer'][other]):
            ck(arb(a).overlaps(arb(b)),'independent_full_consumer_and_band_endpoints_match')
    ck(level['sign']==rev['consumer']['sign']=='positive','both_complete_consumers_strictly_positive')
    ck(arb(level['V_strip'][1])<arb(37)/25,'same_native_band_strictly_below_actual_parent')
    ck(not own['physical_realization_verified'] and not level['original_pair_excluded']
       and not level['Lean_acceptance_claimed'],'no_infinite_or_original_pair_or_Lean_acceptance_claim')

def main():
    exact_cutoff();crosscheck()
    out={'program_sha256':sha(Path(__file__)),
         'input_sha256':{p:sha(ROOT/p) for p in ['r611/native_child.json',
             'r636/refined_source.json','r636/fixed_parent_level.json',
             'r636/review/independent_right.py','r636/review/independent_right.json',
             'r636/mixed_right_recovery.py','r634/refined_source.json']},
         'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values()),
         'scope':'finite exact geometry and independently computed numerical comparison',
         'physical_realization_verified':False,'original_pair_excluded':False,
         'Lean_acceptance_claimed':False}
    (HERE/'compare_and_cutoff.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())},indent=2))

if __name__=='__main__':main()
