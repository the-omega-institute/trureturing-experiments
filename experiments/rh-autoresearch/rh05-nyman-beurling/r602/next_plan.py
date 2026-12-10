"""Measure the remaining certificate floor and price its finite repair.

The plan evaluates no future source node and predicts no future child sign.
Python >=3.12 and python-flint 0.8.0; physical suppliers remain conditional.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import hashlib,importlib.util,json,sys
from flint import arb,ctx
assert sys.version_info >=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(ok,key):assert ok,key;COUNT[key]+=1
def ab(x):x=Q(x);return arb(x.numerator)/x.denominator
def st(x,n=150):return x.str(n,more=True)
def ob(x):return [st(x.lower()),st(x.upper())]
def ball(x):return arb(x[0]).union(arb(x[1]))
def load(name,path):
    s=importlib.util.spec_from_file_location(name,path)
    m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m

def main():
    ctx.prec=22000
    src=read(HERE/'refined_source.json');phy=read(HERE/'native_child.json')
    rev=read(HERE/'review/next_child_audit.json')
    ck(src['program_sha256']==sha(HERE/'refine_source.py') and
       phy['program_sha256']==sha(HERE/'native_child.py') and
       phy['source_sha256']==sha(HERE/'refined_source.json'),'current_owner_source_and_consumer')
    ck(rev['program_sha256']==sha(HERE/'review/next_child_audit.py'),'independent_floor_producer')
    ck(phy['new_common_cf_length']==2808 and phy['unresolved_next_digit_range']==[2,4],
       'fixed_current_original_pair_branch')
    inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
    yc=Q(int(inp['y_num']),int(inp['y_den']));aq=Q(int(inp['a_num']),int(inp['a_den']))
    Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    scale=arb(10)**sm['smooth_floor_places'];smoothmid=arb(2*int(sm['smooth_floor'])+1)/(2*scale)
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    er={k:arb(v) for k,v in src['error_components'].items()}
    analytic=sum((v.upper() for v in er.values()),arb(0))
    finite=arb(src['finite_grid']);source=(finite+arb(0,analytic.upper())).union(arb(src['complete_source']))
    anchor=smoothmid+arb(0,(1/(2*scale)).upper())-source+arb(0,green)
    row=phy['centers'][-1];r=Q(*map(int,row['r']));q,qp=int(row['q']),int(row['qprev'])
    ck(row['stage']==2808 and row['epsilon']==1,'actual_even_current_center')
    historical={k:v for k,v in er.items() if k.startswith('omitted_') and k!='omitted_r602_cutoff_increment'}
    children={}
    for n in (2,3,4,5):
        qn=n*q+qp;child=r+Q(1,q*qn);h=ab(abs(child-yc))
        ck(child.denominator==qn and abs(arb(sm['original_window_coordinate'])+Y*ab(child-yc))<1,
           'full_child_denominator_in_physical_domain')
        physical=1/(2*scale)+green+h*(14-h.log()+arb(3)/2)
        F=anchor+Y*ab(child-yc)+arb(0,(h*(14-h.log()+arb(3)/2)).upper())
        nominal=smoothmid-finite.mid()+Y*ab(child-yc)
        retained=finite.rad()+sum((v.lower() for v in historical.values()),arb(0))
        removable=sum((v.upper() for k,v in er.items() if k not in historical),arb(0))+physical.upper()
        margin=retained.lower()-abs(nominal).upper()-removable.upper()
        sign=1 if F>0 else -1 if F<0 else 0
        ck(sign==rev['children'][str(n)]['sign'] and
           F.overlaps(ball(rev['children'][str(n)]['F'])),'independent_current_child_agreement')
        if n in (3,4):ck(margin>0,'remaining_left_frequency_recovery_cannot_certify_sign')
        children[str(n)]={'F':ob(F),'sign':sign,'nominal_height':ob(nominal),
                         'retained_radius_lower_bound':ob(retained),
                         'maximum_remaining_recovery_shift':ob(removable),
                         'strict_retained_box_margin':ob(margin)}
    # Rebuild the R587 baseline from its retained constituents, substituting
    # an as-yet unacquired 400-node correction of radius <=1e-300.
    old587=read(ROOT/'r587/extended_source.json')
    old573=read(ROOT/'r573/incremental_source.json')
    rawbase=read(ROOT/'r586/precise_grid.json')
    retained_other=arb(rawbase['finite_grid_enclosure'])
    retained_other+=sum((arb(v) for v in old573['parts'].values()),arb(0))/90
    retained_other+=arb(src['repaired_r588_correction'])
    for n in (591,593,594,595,596):retained_other+=arb(read(ROOT/f'r{n}/refined_source.json')['correction'])
    for v in read(ROOT/'r597/refined_source.json')['replacement_corrections'].values():retained_other+=arb(v)
    for n in (601,602):retained_other+=arb(read(ROOT/f'r{n}/refined_source.json')['correction'])
    repaired_finite_radius=retained_other.rad()+arb('1e-300')
    ck(arb(old587['extension']).rad()>arb('3.10e-261'),'dominant_remaining_finite_component')
    ck(repaired_finite_radius<finite.rad()/20,'prospective_finite_radius_improves_by_factor_twenty')
    ctx.prec=2048
    disc=load('r602_plan_discrepancy',ROOT/'r563/denominator_discrepancy.py')
    A,S=int(inp['A']),int(inp['S']);a=ab(aq);h=arb(1)/90;stages=[];future=dict(er)
    for key,obits,nbits,last in [('omitted_r588_cutoff_increment',400,408,-24587),
            ('omitted_new_cutoff_increment',408,416,-25105),
            ('omitted_r593_cutoff_increment',416,424,-25630),
            ('omitted_r596_cutoff_increment',424,432,-26166)]:
        budget=disc.budget(Q(A,S),2**nbits);n0=arb(2**obits+1)
        def envelope(j):
            t=(j*h).exp();ck(n0*t>3,'prospective_monotone_Abel_domain')
            return (ab(budget['C2'])+abs(a)*ab(budget['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
        ck(envelope(last).overlaps(er[key]),'old_historical_endpoint_reproduced')
        end=last
        while not envelope(end)<arb('1e-266'):end+=1
        ck(envelope(end-1)>arb('1e-266'),'minimal_integer_recovery_endpoint')
        tail=envelope(end);future[key]=tail
        stages.append({'debit':key,'old_bits':obits,'new_bits':nbits,
                       'first':last+1,'last':end,'nodes':end-last,'prospective_tail':st(tail)})
    next_analytic=sum((v.upper() for v in future.values()),arb(0))
    combined=repaired_finite_radius+next_analytic
    ck(combined<source.rad()/20,'prospective_complete_radius_improves_by_factor_twenty')
    out={'scope':'current conditional method-floor and prospective finite acquisition; not Lean',
         'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
         'physical_sha256':sha(HERE/'native_child.json'),'independent_floor_sha256':sha(HERE/'review/next_child_audit.json'),
         'stage2808_children':children,'retained_historical_keys':list(historical),
         'remaining_R587_extension_radius':st(arb(old587['extension']).rad()),
         'prospective_R587_repair':{'K_bits':400,'first':-25000,'last':-24601,'nodes':400,
                                   'required_correction_radius_upper':'1e-300','minimum_bits':1536},
         'prospective_reconstructed_finite_radius':st(repaired_finite_radius),
         'prospective_historical_recoveries':stages,
         'prospective_total_nodes':400+sum(s['nodes'] for s in stages),
         'prospective_analytic_radius':st(next_analytic),
         'prospective_complete_radius_before_new_arithmetic_and_serialization':st(combined),
         'future_signed_correction_evaluated':False,'future_actual_child_sign_claimed':False,
         'K_bits':440,'B_bits':456,'h':'1/90','left':27300,'right':580,
         'both_original_fixed_T0_equations_literal_N_preserved':True,
         'actual_error_endpoint_realizability_claimed':False,'original_pair_exclusion_claimed':False,
         'Lean_verification_claimed':False,'verified_metric_delta':0,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'next_plan.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__':main()
