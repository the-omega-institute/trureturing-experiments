"""Sign-independent complete first-fan screen using the prior source ball.

Python >=3.12, python-flint. The physical source transport is a retained
conditional input; this finite arithmetic does not prove original-root exclusion.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; COUNT=Counter()
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,k): assert x,k; COUNT[k]+=1
def ab(x): x=Q(x); return arb(x.numerator)/x.denominator
def out(x): return [x.lower().str(130,more=True),x.upper().str(130,more=True)]
def pair(x): return [str(x.numerator),str(x.denominator)]
def main():
    ctx.prec=22000
    d=read(ROOT/'r596/refined_source.json'); n=read(ROOT/'r596/native_child.json')
    inp=read(ROOT/'r519/input.json'); sm=read(ROOT/'r519/smooth.json')
    ck(d['input_sha256']==n['input_sha256']==sha(ROOT/'r519/input.json'),'one_original_input')
    row=next(x for x in n['centers'] if x['stage']==2803)
    r=Q(*map(int,row['r'])); q=int(row['q']); qp=int(row['qprev'])
    ck(row['epsilon']==-1 and r.denominator==q,'full_odd_center')
    analytic=sum((arb(v).upper() for v in d['error_components'].values()),arb(0))
    source=(arb(d['finite_grid'])+arb(0,analytic.upper())).union(arb(d['complete_source']))
    scale=arb(10)**sm['smooth_floor_places']
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    anchor=smooth-source+arb(0,green)
    Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    yc=Q(int(inp['y_num']),int(inp['y_den'])); C=(2*arb.pi()).log()-arb.const_euler()-1
    def domain(x): return abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1
    def E(h): return h*(14-h.log()+arb(3)/2) if h else arb(0)
    def value(x): return anchor+Y*ab(x-yc)+arb(0,E(ab(abs(x-yc))).upper())
    ck(domain(r) and domain(r-Q(1,2*q*q)),'whole_required_physical_half_cylinder')
    samples={}
    for k in range(1,5):
        qk=k*q+qp; c=r-Q(1,q*qk)
        ck(c.denominator==qk and domain(c),'full_child_denominator_and_domain')
        F=value(c); D=arb(qk)**3*F
        p=qk*(Y+arb(0,(16+arb(qk).log()).upper()))-C
        B=max(arb(0),-D.lower())
        sufficient=bool(B==0 or p.lower()>1+(4*B).log())
        ck(sufficient,'entire_joint_box_below_slab_without_sign_selection')
        samples[str(k)]={'F':out(F),'D':out(D),'positive_slope':out(p),
            'negative_part_cap':out(B),'sign':1 if F>0 else -1 if F<0 else 0,
            'log_slab_rhs':None if B==0 else out(1+(4*B).log()),
            'sign_independent_slab_excluded':sufficient,'full_denominator_bits':qk.bit_length()}
    ck(samples['3']['sign']==0,'prior_third_child_sign_unresolved')
    c4=r-Q(1,q*(4*q+qp)); hm=max(abs(c4-yc),abs(r-yc))
    ck(0<ab(hm)<1 and Y>0 and domain(c4) and domain(r),'uniform_affine_and_modulus_domain')
    lower=(anchor+Y*ab(c4-yc)).lower()-E(ab(hm)).upper()
    ck(lower>0,'uniform_positive_height_for_all_children_at_least_four')
    ck(value(r)>0,'terminal_one_height_positive')
    result={'scope':'prior complete-source joint box already excludes every stage2803 first-fan middle slab; not original roots or Lean',
        'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
        'source_sha256':sha(ROOT/'r596/refined_source.json'),'native_sha256':sha(ROOT/'r596/native_child.json'),
        'stage':2803,'center':pair(r),'q':str(q),'qprev':str(qp),
        'source_radius':out(source.rad()),'samples':samples,'uniform_positive_tail_lower':out(lower),
        'all_integer_first_fan_slabs_excluded':True,'terminal_one_slab_excluded':True,
        'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'prior_fan.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('q','qprev','center')},indent=2))
if __name__=='__main__': main()
