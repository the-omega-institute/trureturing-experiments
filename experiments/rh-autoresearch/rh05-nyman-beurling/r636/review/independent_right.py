"""Independent seven-jet recovery of historical mixed-right source nodes.

Finite exact/directed checks do not prove the infinite source suppliers or
Lean acceptance. Requires Python >= 3.12 and python-flint 0.8.0.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path
import hashlib
import json
import math
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNT = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
STAGES = [('omitted_r608_cutoff_increment',456,464,-28114,-28099),
          ('omitted_r611_cutoff_increment',464,472,-28644,-28623),
          ('omitted_r632_cutoff_increment',472,480,-29193,-29159)]

def ck(ok, key):
    assert ok, key
    COUNT[key] += 1
def read(p): return json.loads((ROOT/p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(q):
    q=Q(q)
    return arb(q.numerator)/q.denominator
def st(x,n=650): return x.str(n,more=True)
def load(name,path):
    spec=spec_from_file_location(name,ROOT/path)
    m=module_from_spec(spec); spec.loader.exec_module(m)
    return m
def bern(x,order):
    x-=math.floor(x)
    return x*x-x+Q(1,6) if order==2 else x**3-Q(3,2)*x*x+x/2

def small_controls():
    ctx.prec=1536
    prefix=load('r636_independent_budget','r632/review/independent_source.py')
    flat=load('r636_independent_small_jet','r501/flattened_laplace.py')
    for S in range(4,19):
      for A in (1,S//2,S-1):
        if math.gcd(A,S)!=1: continue
        phase=Q(A,S)
        old,new=max(1,S//4),S-1
        c2,c3=map(ab,prefix.budget(phase,new))
        mu=arb(1)/(6*S*S)
        for aq in (Q(-1),Q(-1,7)):
          a=ab(aq)
          ev={k:flat.Evaluator(k+1,A,S) for k in (old,new)}
          h=arb(1)/3
          n0=arb(old+1)
          coefficient=c2+mu*(new-old)/2+abs(a)*c3/(3*n0)
          J=7
          T=(J*h).exp()
          ck(n0*T>3,'native_monotone_log_grid_domain_small')
          tail=coefficient*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)
          actual=arb(0)
          for j in range(J+1,J+16):
            t=(j*h).exp()
            direct=sum(((-n*t).exp()*(n*ab(bern(n*phase,2))-a*ab(bern(n*phase,3))/3)
                        for n in range(old+1,new+1)),arb(0))*t**3/2
            got=(flat.extract(ev[new].flattened(t),a)-flat.extract(ev[old].flattened(t),a))*t**3/2
            ck(got.overlaps(direct),'seven_jet_matches_literal_Bernoulli_increment_small')
            actual+=h*abs(direct)
            envelope=coefficient*n0*t**3*(-n0*t).exp()
            ck(abs(direct)<envelope,'complete_Abel_pointwise_bound_small')
            previous=(arb(j-1)*h).exp()
            ck(envelope<coefficient*n0*previous**3*(-n0*previous).exp(),
               'decreasing_log_grid_envelope_small')
          ck(actual<tail,'absolute_omitted_right_grid_sum_small')

def acquire():
    ctx.prec=4096
    inp,old=read('r519/input.json'),read('r634/refined_source.json')
    ck(sha(ROOT/'r519/input.json')==old['input_sha256']==FIXED,'same_original_input')
    ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(480,496,29845,588,'1/90'),
       'same_original_source_and_grid')
    A,S=int(inp['A']),int(inp['S'])
    aq=Q(int(inp['a_num']),int(inp['a_den']))
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(yc%1==Q(A,S),'actual_source_phase_not_parent')
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<=1,
       'actual_source_moving_coefficient')
    a,h,mu=ab(aq),arb(1)/90,arb(1)/(6*arb(S)**2)
    historical=read('r630/source_increment.json')['selected_nodes']
    for key,ob,nb,J,end in STAGES[:2]:
        rows=[r['j'] for r in historical if r['stage']==key]
        ck(max(rows)==J,'actual_historical_endpoint_reconstructed')
        ck(old['error_components'][key]==read('r630/refined_source.json')['error_components'][key],
           'historical_debit_preserved_through_later_rounds')
    ck(read('r632/refined_source.json')['last_j']==STAGES[-1][3],
       'actual_K480_last_acquired_endpoint')
    prefix=load('r636_independent_native_budget','r632/review/independent_source.py')
    jet=load('r636_independent_native_jet','r501/flattened_laplace.py')
    ev={bits:jet.Evaluator(2**bits+1,A,S) for bits in (456,464,472,480)}
    errors=dict(old['error_components'])
    rows=[];parts={};tail_data={}
    correction=arb(0)
    for key,ob,nb,J,end in STAGES:
        c2,c3=map(ab,prefix.budget(Q(A,S),2**nb))
        n0=arb(2**ob+1)
        mean=mu*(2**nb-2**ob)/2
        coefficient=c2+mean+abs(a)*c3/(3*n0)
        def tail(index):
            t=(arb(index)*h).exp()
            ck(n0*t>3,'native_complete_Abel_monotone_domain')
            return coefficient*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
        ck(tail(J).overlaps(arb(errors[key])),'old_debit_reconstructed_at_actual_endpoint')
        ck(tail(end)<arb('1e-290')<tail(end-1),'minimal_new_endpoint_below_target')
        subtotal=arb(0)
        for j in range(J+1,end+1):
            t=(arb(j)*h).exp()
            value=(jet.extract(ev[nb].flattened(t),a)-jet.extract(ev[ob].flattened(t),a))*t**3/2
            ck(value.is_finite() and value.rad()<arb('1e-500'),'independent_actual_signed_source_node')
            rows.append({'stage':key,'j':j,'value':st(value)})
            ck(arb(rows[-1]['value']).contains(value),'outward_native_node_serialization')
            subtotal+=value
        parts[key]=st(h*subtotal)
        correction+=h*subtotal
        errors[key]=st(tail(end),180)
        tail_data[key]={'old_bits':ob,'new_bits':nb,'old_endpoint':J,'new_endpoint':end,
                        'mean_coefficient':st(mean,180),'new_debit':errors[key]}
    ck(len(rows)==70 and len({(r['stage'],r['j']) for r in rows})==70,
       'all_seventy_new_grid_nodes_no_duplicate')
    for k,v in old['error_components'].items():
        if k not in parts: ck(errors[k]==v,'untargeted_allowance_byte_exact')
    ck(len(errors)==15 and all(arb(v)>0 for v in errors.values()),'all_fifteen_positive_debits_retained')
    finite=arb(old['finite_grid'])+correction
    analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
    source=finite+arb(0,analytic.upper())
    ck(arb(old['complete_source']).contains(source),'complete_new_source_nested')
    ck(finite.rad()<arb('1e-289'),'inherited_carrier_radius_retained')
    return {'input_sha256':FIXED,'old_source_sha256':sha(ROOT/'r634/refined_source.json'),
            'tail_data':tail_data,'selected_nodes':rows,'parts':parts,
            'correction':st(correction),'finite_grid':st(finite),
            'error_components':errors,'analytic_radius':st(analytic,180),'complete_source':st(source),
            'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius']}

def consume(src):
    ctx.prec=60000
    inp,sm,phy,native=[read(p) for p in ['r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']]
    cc=native['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev'])
    u0=int(Q(*map(int,cc['r']))*q);u1=(u0*q0+1)//q
    ck(u1*q-u0*q0==1,'literal_unimodular_physical_chart')
    B,P=5*q+q0,5*u0+u1
    D2,P2=73*q+15*q0,73*u0+15*u1
    D3,P3=107*q+22*q0,107*u0+22*u1
    p,D=5784*u0+1189*u1,5784*q+1189*q0
    parent=Q(p,D)
    inv=5317*q+1093*q0
    ck(p==37*P3+25*P2 and D==37*D3+25*D2,'parent_V37_over25_full_physical_chart')
    ck(parent==Q(5784*u0+1189*u1,5784*q+1189*q0),'actual_X_1189_over5784')
    ck(p*inv%D==1,'literal_parent_modular_inverse')
    ck(len(str(D))==1459,'full_physical_denominator_1459_digits')
    ck(len(str(((1000*parent+1)/(2001*parent+2)).denominator))==4094,
       'full_original_H_argument_denominator_4094_digits')
    for i in range(1,22):
      for sign in (-1,1):
        eps=sign*Q(i,100000)
        V=Q(37,25)+eps
        x=(P3*V+P2)/(D3*V+D2)
        displacement=D*D*(x-parent)
        ck(displacement==625*eps/(1+Q(25*D3,D)*eps),'both_orientation_literal_parent_displacement')
        ck(Q(inv,D)+1/displacement==Q(23,25)+1/(625*eps),'both_orientation_literal_reciprocal_phase')
        ck((x-parent)*eps>0,'literal_positive_physical_orientation')
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places']==4037,'same_original_smooth_floor')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(x).upper() for x in sm['Green_error_components']),arb(0)).upper())
    analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        displacement=ab(x-yc)
        distance=abs(displacement)
        ck(-1<arb(sm['original_window_coordinate'])+Y*displacement<1,'same_T0_physical_window')
        transport=distance*(arb(31)/2-distance.log())
        return smooth-source+Y*displacement+arb(0,green)+arb(0,transport.upper())
    value=level(parent)
    constant=1-(2*arb.pi()).log()+arb.const_euler()
    delta=5*arb(D)/Y
    upper=arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-constant-1
    lower=-2*arb(D).log()+constant+arb(2).log()+delta+1
    window=upper+(2*arb(D)).log()-(upper+lower).log()
    ck(delta<arb(1)/4 and upper+lower>1,'same_original_straddle_window_domain')
    alpha=Q(P,B)
    fa=level(alpha)
    Q0=4*q+q0
    E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y
    thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    beta_lo,beta_hi=ab(Q(q,B))+1/thi,ab(Q(q,B))+1/tlo
    vlo,vhi=1/(beta_hi-7),1/(beta_lo-7)
    Wlo,Whi=1/(vhi-2),1/(vlo-2)
    Vlo,Vhi=1/(Whi-1),1/(Wlo-1)
    w=lambda t:(arb(B)+q*t)/(5*arb(B)-q0*t)
    ck(tlo>0 and 7<beta_lo<beta_hi<8 and 2<vlo<vhi<3 and 1<Wlo<Whi<2,
       'unchanged_reciprocal_cells')
    previous=read('r634/fixed_parent_level.json')['native_w_strip']
    ck(w(tlo)>arb(previous[0]) and w(thi)<arb(previous[1]),'strictly_nested_original_native_band')
    negative_log=-(-value).log() if value<0 else None
    excluded=bool(value>0 or (negative_log is not None and negative_log<window))
    return {'physical_denominator_digits':1459,'original_H_denominator_digits':4094,
            'level_bounds':[st(value.lower(),180),st(value.upper(),180)],
            'sign':'positive' if value>0 else 'negative' if value<0 else 'unresolved',
            'parent_straddle_log_window_lower':st(window.lower(),180),
            'endpoint_and_straddle_conditionally_excluded':excluded,
            'negative_log_inverse_upper':st(negative_log.upper(),180) if negative_log else None,
            'original_native_w_band':[st(w(tlo).lower(),180),st(w(thi).upper(),180)],
            'new_V_band':[st(Vlo.lower(),180),st(Vhi.upper(),180)],
            'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False}

def main():
    small_controls()
    src=acquire()
    out={'program_sha256':sha(Path(__file__)),'source':src,'consumer':consume(src),
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),
         'review_independent_before_owner_read':True}
    (HERE/'independent_right.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'correction':src['correction'],'analytic_radius':src['analytic_radius'],
                      'consumer':out['consumer'],'total_assertions':out['total_assertions']},indent=2),flush=True)

if __name__=='__main__':main()
