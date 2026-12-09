"""Same-height rational-anchor acquisition with original complete errors.

Python >=3.12, python-flint0.8.0. Conditional arithmetic, not Lean.
"""
import argparse
import hashlib
import importlib.util
import json
import sys
from fractions import Fraction as F
from pathlib import Path
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
OUT=Path(__file__).resolve().parent
ROOT=OUT.parent
P=704

def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m

def read(path): return json.loads(path.read_text())
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def ball(x):
    x=F(x); return arb(x.numerator)/x.denominator

def acquire():
    data=read(ROOT/'r514/transport_cell.json')
    c=F(*(int(x) for x in data['mediant']))
    lo,hi=[F(*(int(x) for x in e)) for e in data['certificates'][1]['corridor']]
    assert lo<c<hi
    # Reuse the complete original-parent and exact-input acquisition, without
    # copying its source evaluator or changing an upstream retained source.
    old=load('original_anchor',ROOT/'r513/signed_source.py')
    old.OUT=OUT; old.ANCHOR=c
    original_read=old.read
    def mapped_read(path):
        if path==ROOT/'r512/transport_cell.json': return data
        return original_read(path)
    old.read=mapped_read
    old.acquire()
    inp=read(OUT/'input.json')
    assert F(int(inp['s_num']),int(inp['s_den']))==c
    # The inherited provenance key names r512; replace with the actual geometry.
    inp.pop('upstream_r512_corridor_sha256',None)
    inp['upstream_r514_corridor_sha256']=sha(ROOT/'r514/transport_cell.json')
    (OUT/'input.json').write_text(json.dumps(inp,indent=2)+'\n')
    sm=read(OUT/'smooth.json'); sm['input_sha256']=sha(OUT/'input.json')
    (OUT/'smooth.json').write_text(json.dumps(sm,indent=2)+'\n')
    print('acquired exact new anchor and same parent; inherited p576 schedule is diagnostic only',flush=True)

def source():
    flat=load('literal_source',ROOT/'r501/flattened_laplace.py')
    flat.run(OUT/'input.json',OUT/'source704.json',P,2048)

def test():
    old=load('original_finite_checks',ROOT/'r509/signed_anchor.py')
    old.OUT=OUT
    old.exact_checks()

def compare():
    ctx.prec=20000
    count=0
    def check(value):
        nonlocal count
        assert value
        count+=1
    inp,sm,src=[read(OUT/x) for x in ['input.json','smooth.json','source704.json']]
    check(src['input_sha256']==sm['input_sha256']==sha(OUT/'input.json'))
    check(src['p']==P and src['bits']==2048)
    check((inp['b'],inp['d'],inp['sigma'])==(1000,2001,1))
    check(len(src['error_components'])==4)
    finite=arb(src['approximation'])
    check(finite.rad()>=arb(src['arithmetic_radius']).upper())
    rad=max(arb(src['analytic_radius']).upper(),
        sum((arb(x).upper() for x in src['error_components'].values()),arb(0)).upper())
    check(rad>0)
    J=finite+arb(0,rad)
    scale=arb(10)**sm['smooth_floor_places']
    index=int(sm['smooth_floor'])
    C=arb(2*index+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    check(C.overlaps(arb(sm['Csm'])))
    Esm=max(arb(sm['complete_Green_error']).upper(),
        sum((arb(x).upper() for x in sm['Green_error_components']),arb(0)).upper())
    R=C-J
    Fvalue=R+arb(0,Esm)
    lam=arb(sm['log10_Y'])*arb(10).log()
    Y=lam.exp()
    BJ=2/Y*(3+(Y/2).log())
    lin=24/Y
    green=4/Y**2
    check(Esm<green)
    debit=BJ+lin+green
    # ONE Green allowance at the actual root. The anchor F interval is not
    # substituted here, as that would charge its pointwise error again.
    root_v=-R+arb(0,debit.upper())
    check(Fvalue<0 or Fvalue>0)
    check(root_v<0 or root_v>0)
    c=F(int(inp['s_num']),int(inp['s_den']))
    geom=read(ROOT/'r514/transport_cell.json')
    check(c==F(*(int(x) for x in geom['mediant'])))
    a,m=c.numerator,c.denominator
    digits=[]
    while a:
        k,b=divmod(m,a); digits.append(k); m,a=a,b
    check(len(digits)==200 and digits[-1]==8)
    def convergents(ds):
        p0,p1,q0,q1=1,0,0,1
        for digit in ds:
            p0,p1=p1,digit*p1+p0
            q0,q1=q1,digit*q1+q0
        return p1,q1,p0,q0
    even=convergents(digits)
    odd=convergents(digits[:-1]+[digits[-1]-1,1])
    qc,rc,Pnum,Pprev=(int(inp[x]) for x in ['chart_q','chart_r','chart_P','chart_Pprev'])
    check(Pprev*qc-Pnum*rc==1 and 0<=rc<qc)
    summaries=[]
    for name,values,sign in [('odd',odd,-1),('even',even,1)]:
        p,q,pp,r=values
        check(F(p,q)==c and pp*q-p*r==sign)
        S0,S1=qc*q+rc*p,qc*r+rc*pp
        check(S0==int(inp['S']) and 0<S1<S0)
        aligned=bool(root_v>0) if sign==1 else bool(root_v<0)
        summary={'parity':name,'sign':sign,'q':str(q),'r':str(r),
            'p_prev':str(pp),'S0':str(S0),'S1':str(S1),
            'entire_side_excluded':not aligned}
        if aligned:
            w=sign*Y/(root_v*arb(S0)**2)-arb(S1)/S0
            unit_domain=bool(w>1)
            summary.update({'reciprocal_parameter':w.str(100),
                'CF_unit_domain_certified':unit_domain})
            if unit_domain:
                # w=b+z, including both closed-cell endpoints. Interpret as
                # CF digits only after checking the unit parameter domain.
                bmin=int((w.lower()-1).ceil().unique_fmpz())
                bmax=int(w.upper().floor().unique_fmpz())
                check(bmin<=bmax)
                summary['possible_integer_digit_bounds']=[bmin,bmax]
        summaries.append(summary)
    surviving_odd_chart=None
    if root_v>0:
        p,q,pp,r=even
        S0,S1plus=qc*q+rc*p,qc*r+rc*pp
        w=Y/(root_v*arb(S0)**2)-arb(S1plus)/S0
        if w>1 and w<2:
            cplus=F(p+pp,q+r)
            lo,hi=[F(*(int(x) for x in e)) for e in geom['certificates'][1]['corridor']]
            check(lo<c<cplus<hi)
            check(p*(q+r)-(p+pp)*q==-1)
            yplus=int(inp['chart_integer'])+(Pnum+Pprev*cplus)/(qc+rc*cplus)
            check(yplus.denominator==S0+S1plus)
            prefix_cap=sum(x+3 for x in digits+[1])
            check(prefix_cap==1764)
            vplus=Y/(arb(S0)*(S0+S1plus))
            Fplus=R+vplus+arb(0,debit.upper())
            check(Fplus>0)
            z=w-1
            check(z>0 and z<1)
            surviving_odd_chart={'anchor':[str(cplus.numerator),str(cplus.denominator)],
                'prefix_length':201,'appended_canonical_digit':1,
                'finite_prefix_U_cap':prefix_cap,
                'matrix':[str(p+pp),str(p),str(q+r),str(q)],
                'physical_denominator':str(S0+S1plus),
                'physical_affine_slope':str(S0),
                'F_anchor_from_complete_transport':Fplus.str(110),
                'common_delta_from_complete_transport':(arb(S0+S1plus)**3*Fplus).str(110),
                'necessary_root_child_parameter':z.str(110),
                'new_source_grid_used':False,'uniqueness_claimed':False}
    S0=int(inp['S'])
    delta=arb(S0)**3*Fvalue
    check(delta<0 or delta>0)
    check(abs(delta)>1)
    # This is the SAME q^3 E(c), not the parent E(c) alone.
    Qc=ball(qc+rc*c)
    check(c.denominator*(qc+rc*c)==S0)
    parentE=Qc**3*Fvalue
    check(abs(parentE)>arb.pi()**2/24)
    normalized_odd_upper=R+debit
    fourier_certificate=None
    if root_v>0:
        check(normalized_odd_upper<0)
        joint_margin=-arb(S0)**3*normalized_odd_upper
        check(joint_margin>1)
        check(arb.pi()**2/36<arb(1)/3)
        check(F(2,3*13**3)<1)
        # K_M=delta+H-Jrec-t^3*f_M; K_M<=-joint_margin+a_M.
        # Exclusion requires K_M < -a_M, thus TWO omitted-tail radii.
        fourier_certificate={'all_integer_M_ge_one':True,'M_one_suffices':True,
            't_range':'0<t<=1/13','joint_margin_lower':joint_margin.lower().str(100),
            'two_tail_radii_upper':'2/(3*13^3)',
            'strict_gap_lower':(joint_margin-arb(2)/(3*13**3)).lower().str(100),
            'separate_H_J_acquisition_claimed':False}
    delta_scale=arb(S0)**3
    out={'scope':'conditional written mathematics; not Lean/kernel acceptance',
        'condition':sm['condition']+'; original complete source transport and all-return window',
        'input_sha256':sha(OUT/'input.json'),'source_sha256':sha(OUT/'source704.json'),
        'geometry_sha256':sha(ROOT/'r514/transport_cell.json'),
        'anchor':[str(c.numerator),str(c.denominator)],'F':Fvalue.str(120),
        'C_minus_J':R.str(120),'F_bounds':[Fvalue.lower().str(120),Fvalue.upper().str(120)],
        'complete_source':J.str(230),'analytic_radius_used':rad.str(60),
        'arithmetic_serialized_radius':finite.rad().str(60),
        'original_arithmetic_radius':src['arithmetic_radius'],
        'all_four_source_errors':src['error_components'],
        'Green_error_used':Esm.str(60),'source_transport':BJ.str(60),
        'linearization':lin.str(60),'root_Green_allowance':green.str(60),
        'transport_debit':debit.str(60),'root_scaled_displacement':root_v.str(120),
        'common_anchor_delta':delta.str(120),'parent_E':parentE.str(100),
        'delta_error_radii':{'source_analytic':(delta_scale*rad).str(70),
            'finite_source_serialized':(delta_scale*finite.rad()).str(70),
            'smooth_floor':(delta_scale*C.rad()).str(70),
            'anchor_Green':(delta_scale*Esm).str(70)},
        'normalized_odd_combined_residual_upper':normalized_odd_upper.str(120),
        'joint_finite_Fourier_certificate':fourier_certificate,
        'surviving_root_candidate_odd_chart':surviving_odd_chart,
        'canonical_even_prefix_length':len(digits),'odd_prefix_length':len(digits)+1,
        'charts':summaries,'assertions':count,
        'paired_H_J_acquired':False,'all_root_uniqueness_claimed':False,
        'Lean_verification_claimed':False,'verified_metric_delta':0}
    (OUT/'anchor_exclusion.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('mode',choices=['acquire','source','test','compare']); a=ap.parse_args()
    {'acquire':acquire,'source':source,'test':test,'compare':compare}[a.mode]()
