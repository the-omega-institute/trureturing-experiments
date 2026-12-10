"""Fixed-frequency error-box obstruction and prospective refinement budget.

This is an obstruction to certifying signs with retained componentwise
bounds. It is not a countermodel to the literal physical source.
"""
from __future__ import annotations
import hashlib, importlib.util, json, sys
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from flint import arb, ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,k):assert x,k;COUNT[k]+=1
def ab(x):x=Q(x);return arb(x.numerator)/x.denominator
def st(x,n=120):return x.str(n,more=True)
def load(n,p):
    s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def main():
    ctx.prec=22000
    inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
    src=read(HERE/'refined_source.json');native=read(HERE/'native_child.json')
    phys=read(ROOT/'r558/joint_supplier.json')['physical']
    ck(src['input_sha256']==native['input_sha256']==sha(ROOT/'r519/input.json'),'same_original_input')
    ck(native['source_sha256']==sha(HERE/'refined_source.json'),'same_serialized_source')
    ck(native['program_sha256']==sha(HERE/'native_child.py'),'same_physical_consumer')
    scale=arb(10)**sm['smooth_floor_places']
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    Y=arb(phys['fresh_Y_ball_absolute_precision_retained']);yc=Q(int(inp['y_num']),int(inp['y_den']))
    finite=arb(src['finite_grid']);L=arb(src['error_components']['left']).upper();R=arb(src['error_components']['source']).lower()
    rows={}
    for n in (17,18):
        node=native['fixed_stage2794_fan']['samples'][str(n)]
        cn=Q(int(node['center'][0]),int(node['center'][1]));h=ab(abs(cn-yc))
        # All physical and finite arithmetic errors remain inside center.
        # Other analytic components may be zero within their admitted boxes.
        center=smooth-finite+Y*ab(cn-yc)+arb(0,(green+h*(14-h.log()+arb(3)/2)).upper())
        margin=R-(abs(center).upper()+L)
        ck(margin>0,'uniform_frequency_box_straddling_for_every_left_correction')
        ck(margin>arb('1e-250'),'strict_margin_target')
        rows[str(n)]={'center_with_finite_smooth_Green_and_transport_errors':st(center),
            'max_abs_center_plus_left':st(abs(center).upper()+L),'retained_frequency_radius_lower':st(R),
            'strict_uniform_straddling_margin':st(margin),
            'all_remaining_left_corrections_covered':True,'literal_source_countermodel_claimed':False}
    # Lrec = q^2*Delta/(w1*w2). The existing gap barrier puts the
    # actual original pair in the short reciprocal-chord regime.
    fixed=native['centers'][0];q=int(fixed['q']);wmin=arb(fixed['u_root'][0]).lower()
    gap=arb(native['complete_source_gap_barrier'][0]).lower()
    reciprocal_log=gap-2*arb(q).log()+2*wmin.log()
    ck(wmin>0,'positive_original_coordinate_floor')
    ck(reciprocal_log>arb('4.88895018e4070'),'original_reciprocal_chord_exponentially_short')
    # Prospective only: no new-frequency nodes are evaluated here.
    disc=load('r592_prospective',ROOT/'r563/denominator_discrepancy.py')
    x=Q(int(inp['A']),int(inp['S']));a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
    Kold,K,B=2**416,2**424,2**440;h=arb(1)/90
    bk=disc.budget(x,K);bb=disc.budget(x,B);bg=disc.budget(x,x.denominator-1)
    mu=arb(1)/(6*arb(x.denominator)**2);tl=(-26300*h).exp();ts=(-25659*h).exp();n0=arb(Kold+1)
    left=mu*tl/2+ab(bk['C2'])*tl**2/(2*arb(1).exp())+abs(a)*ab(bk['C3'])*tl**3/18
    freq=mu/K+ab(bb['C2'])/(K+1)**2+ab(bg['C2'])/(B+1)**2
    freq+=abs(a)/3*(ab(bb['C3'])/(K+1)**3+ab(bg['C3'])/(B+1)**3)
    ck(n0*ts>3,'prospective_finite_Abel_decreasing_envelope')
    omitted=(ab(bk['C2'])+abs(a)*ab(bk['C3'])/(3*n0))*(-n0*ts).exp()*(ts**2+2*ts/n0+2/n0**2)
    errors={k:arb(v) for k,v in src['error_components'].items()}
    errors['left']=left;errors['source']=freq;errors['prospective_signed_cutoff_omission']=omitted
    prospective=sum((v.upper() for v in errors.values()),arb(0))
    ck(prospective>arb('1.06e-252'),'prospective_rejects_too_small_rounding_bound')
    ck(prospective<arb('1.062e-252'),'prospective_complete_analytic_radius')
    ck(prospective<R/1000,'prospective_frequency_floor_reduction')
    out={'scope':'conditional finite error-box certificate and prospective budget; no new source nodes or Lean acceptance',
        'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
        'native_sha256':sha(HERE/'native_child.json'),'input_sha256':sha(ROOT/'r519/input.json'),
        'all_left_only_obstruction':rows,'original_pair_reciprocal_log_lower':st(reciprocal_log),
        'prospective_parameters':{'K_bits':424,'B_bits':440,'left':26300,'right':580,'h':'1/90',
            'new_left_first':-26300,'new_left_last':-25901,'new_left_count':400,
            'signed_cutoff_first':-25900,'signed_cutoff_last':-25659,'signed_cutoff_count':242,
            'remaining_cutoff_first':-25658,'node_acquisition_performed':False},
        'prospective_errors':{k:st(v) for k,v in errors.items()},'prospective_analytic_radius':st(prospective),
        'original_pair_excluded':False,'both_original_equations_and_literal_N_preserved':True,
        'fixed_K_improved_frequency_bound_ruled_out':False,'literal_source_countermodel_claimed':False,
        'frequency_error_is_one_shared_scalar':True,'arbitrary_joint_child_signs_claimed':False,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'frequency_floor.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
