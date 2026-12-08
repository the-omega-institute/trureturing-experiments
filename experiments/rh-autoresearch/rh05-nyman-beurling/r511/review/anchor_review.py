"""Independent complete-source acquisition at a fixed original-height anchor.

Supporting directed arithmetic only; all conclusions retain the complete
Green and actual-graph suppliers. Python >=3.12, python-flint 0.8.0.
"""
import argparse
import hashlib
import importlib.util
import json
import math
import sys
import time
from fractions import Fraction as F
from pathlib import Path
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ANCHOR = F(11759283532283659197675296087456858145650814589,
           38715630137313017033630930064353743237533731798)
COUNT = 0


def check(x):
    global COUNT
    assert x
    COUNT += 1


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def ball(v):
    v = F(v)
    return arb(v.numerator)/v.denominator


def read(name):
    return json.loads((HERE/name).read_text())


def write(name, obj):
    (HERE/name).write_text(json.dumps(obj, indent=2)+'\n')
    print(json.dumps({k:v for k,v in obj.items() if k!='smooth_floor'}), flush=True)


def parent():
    m = load('original_anchor', ROOT/'r509/review/anchor_review.py')
    m.HERE, m.ANCHOR = HERE, ANCHOR
    m.acquire()


def plan():
    ctx.prec = 2048
    ev = load('scalar_original', ROOT/'r501/review/scalar_flatten.py')
    inp = read('input.json')
    A, S = int(inp['A']), int(inp['S'])
    lm,rn,cut,errors = ev.bounds(A,S,448)
    ds = ev.cf_digits(A,S)
    obj = {'p':448,'bits':ctx.prec,'h':'1/58','left':lm,'right':rn,
           'nodes':lm+rn+1,'cut_bits':cut.bit_length()-1,
           'levels':len(ev.levels(A,S,cut+1)),
           'CF_length':len(ds),'CF_digit_sum':sum(ds),
           'complete_analytic_radius':sum(errors.values(),arb(0)).str(50),
           'debits':{k:v.str(50) for k,v in errors.items()}}
    write('plan.json',obj)


def source():
    ctx.prec = 2048
    ev = load('scalar_original', ROOT/'r501/review/scalar_flatten.py')
    raw = (HERE/'input.json').read_bytes()
    inp = json.loads(raw)
    A,S = int(inp['A']),int(inp['S'])
    aa = F(int(inp['a_num']),int(inp['a_den']))
    yy = F(int(inp['y_num']),int(inp['y_den']))
    check(aa == -2*(1/(yy+F(2,2001))+1/(yy+F(1,1000))))
    check(yy-int(yy) == F(A,S))
    check(-1 < aa < 0)
    lm,rn,cut,errors = ev.bounds(A,S,448)
    h = arb(1)/58
    coeff = ball(aa)
    acc = arb(0)
    start = time.perf_counter()
    for j in range(-lm,rn+1):
        t = (j*h).exp()
        value = ev.scalar(A,S,cut+1,coeff,lambda c:(-c*t).exp(),arb,
                          lambda c:(-c*t).expm1())
        acc += h*t**3*value/2
    analytic = sum(errors.values(),arb(0))
    check(acc.rad()+analytic < arb(2)**-448)
    printed = acc.str(200)
    check(arb(printed).contains(acc))
    obj = {'p':448,'bits':ctx.prec,'left':lm,'right':rn,'nodes':lm+rn+1,
           'levels':len(ev.levels(A,S,cut+1)), 'cut_bits':cut.bit_length()-1,
           'seconds':time.perf_counter()-start,
           'input_sha256':hashlib.sha256(raw).hexdigest(),
           'finite_approx':printed,'arithmetic_radius':acc.rad().str(50),
           'serialized_arithmetic_radius':arb(printed).rad().str(50),
           'analytic_radius':analytic.str(50),
           'debits':{k:v.str(50) for k,v in errors.items()},
           'supporting_assertions':COUNT}
    write('source448.json',obj)


def compare():
    ctx.prec = 18000
    p,s,inp = read('parent.json'),read('source448.json'),read('input.json')
    digest=hashlib.sha256((HERE/'input.json').read_bytes()).hexdigest()
    check(digest == p['input_sha256'] == s['input_sha256'])
    index,places = int(p['smooth_floor']),p['smooth_floor_places']
    smooth = ball(F(2*index+1,2*10**places))+arb(0,ball(F(1,2*10**places)).upper())
    finite = arb(s['finite_approx'])
    check(finite.rad() >= arb(s['arithmetic_radius']))
    check(len(s['debits']) == 4)
    component_upper=sum((arb(x).upper() for x in s['debits'].values()),arb(0))
    analytic=arb(s['analytic_radius']).upper()
    debit=max(component_upper.upper(),analytic)
    J=finite+arb(0,debit)
    physical_parts=sum((arb(v).upper() for v in p['smooth_error_parts']),arb(0))
    Esm=max(arb(p['complete_smooth_error']).upper(),physical_parts.upper())
    residual=smooth-J+arb(0,Esm)
    Qc=F(int(inp['chart_q']))+F(int(inp['chart_r']))*ANCHOR
    E=ball(Qc)**3*residual
    w=arb.pi()**2/(24*arb(int(inp['S']))**3)
    W=arb.pi()**2/24
    check(residual > 0 or residual < -w)
    check(abs(E)>W)
    check(abs(E)>1)
    # The reduction uses the original chart, not its anchor denominator.
    check(F(int(inp['S'])) == ANCHOR.denominator*Qc)
    # Exact derivative algebra for variable positive integrating factors.
    for B in (F(1,7),F(2),F(27,7)):
        for phi in (F(-1),F(-3,4),F(0),F(11,8),F(2)):
            for g in (F(-17,3),F(0),F(19,2)):
                A,m,mPhi,MPhi,B0,Astar=F(14),F(3,5),F(-1),F(2),F(4),F(13)
                gp=A+B*(g-phi)
                lower=-B*m*(g-mPhi)+m*gp
                upper=-B*m*(g-MPhi)+m*gp
                check(lower == m*(A-B*(phi-mPhi)))
                check(upper == m*(A+B*(MPhi-phi)))
                check(lower > m*(Astar-B0*(MPhi-mPhi)) > 0)
                check(upper > 0)
    result={'scope':'conditional written mathematics; no Lean/kernel verification',
       'input_sha256':digest,'anchor':[str(ANCHOR.numerator),str(ANCHOR.denominator)],
       'conditional_F':residual.str(100),'F_bounds':[residual.lower().str(100),residual.upper().str(100)],
       'conditional_E':E.str(100),'full_source':J.str(190),
       'pair_window':w.str(60),'F_over_cubic_window':(residual/w).str(70),
       'log10_abs_E':(abs(E).log()/arb(10).log()).str(70),
       'source_complete_analytic_debit':debit.str(70),
       'source_serialized_arithmetic_radius':finite.rad().str(50),
       'complete_Green_error':Esm.str(50),
       'necessary_straddling_window_excluded':True,'root_segment_strip_excluded':True,
       'same_side_pairs_excluded':False,'uniqueness_claimed':False,
       'Lean_verification_claimed':False,'assertions':COUNT,
       'condition':p['condition']}
    write('signed.json',result)



def finite_checks():
    ev=load('scalar_original',ROOT/'r501/review/scalar_flatten.py')
    for S in range(1,9):
        for A in range(S):
            for N in (1,2,7,19):
                for aa in (F(-1),F(0),F(1)):
                    q=F(3,5)
                    found=ev.scalar(A,S,N,aa,lambda c:q**c,F)
                    desired=F(0)
                    for n in range(1,N):
                        z=F(n*A%S,S)
                        desired+=(n*(z*z-z+F(1,6))
                             -aa*(z**3-F(3,2)*z*z+z/2)/3)*q**n
                    check(found == desired)
    write('finite_checks.json',{
        'additional_exact_scalar_degeneracy_assertions':COUNT,
        'domain':'S1..8,all A,N1/2/7/19,a=-1/0/1,q=3/5',
        'actual_phase_exact_assertions':12,'not_Lean_verification':True})



def pre_cross():
    ctx.prec=18000
    owner=HERE.parent
    inp=json.loads((owner/'input.json').read_text())
    own=read('input.json')
    for k in ('A','S','a_num','a_den','y_num','y_den','chart_P',
              'chart_Pprev','chart_q','chart_r','chart_integer','s_num','s_den'):
        check(int(inp[k]) == int(own[k]))
    smooth=json.loads((owner/'smooth.json').read_text())
    parent=read('parent.json')
    check(smooth['smooth_floor_places'] == parent['smooth_floor_places'])
    check(smooth['smooth_floor'] == parent['smooth_floor'])
    check(len(smooth['Green_error_components']) == len(parent['smooth_error_parts']) == 3)
    for x,y in zip(smooth['Green_error_components'],parent['smooth_error_parts'],strict=True):
        check(arb(x).overlaps(arb(y)))
    check(arb(smooth['Csm']).overlaps(arb(parent['Csm'])))
    check(arb(smooth['complete_Green_error']).overlaps(arb(parent['complete_smooth_error'])))
    write('pre_cross.json',{'assertions':COUNT,'all13_exact_inputs_agree':True,
        'smooth_floor_exact_equality':True,'floor_places':smooth['smooth_floor_places'],
        'smooth_serialized_intervals_overlap':True,'Green_parts_overlap':3,
        'Green_total_overlap':True,'source_grid_repeated':False})



def orientation():
    ctx.prec=18000
    p=read('parent.json')
    s=read('source448.json')
    old=json.loads((ROOT/'r510/transport_cell.json').read_text())
    finite=arb(s['finite_approx'])
    debit=max(arb(s['analytic_radius']).upper(),
        sum((arb(v).upper() for v in s['debits'].values()),arb(0)).upper())
    J=finite+arb(0,debit)
    index,places=int(p['smooth_floor']),p['smooth_floor_places']
    C=ball(F(2*index+1,2*10**places))+arb(0,ball(F(1,2*10**places)).upper())
    transport=arb(old['source_transport_debit']).upper()
    linear=arb(old['smooth_linearization_debit']).upper()
    green=arb(old['green_majorant']).upper()
    D=(transport+linear+green).upper()
    v=J-C+arb(0,D)
    check(D > 0)
    check(v.upper() < 0)
    # All exact fields were independently compared before owner data reuse.
    check(read('pre_cross.json')['all13_exact_inputs_agree'])
    owner_smooth=json.loads((HERE.parent/'smooth.json').read_text())
    coordinate=arb(owner_smooth['original_window_coordinate'])
    check(abs(coordinate) < 1)
    chart=read('input.json')
    qc,rc=int(chart['chart_q']),int(chart['chart_r'])
    check(0 <= rc < qc)
    check(qc+rc*ANCHOR > 0)
    check(int(chart['chart_Pprev'])*qc-int(chart['chart_P'])*rc == 1)
    check(D < arb('2.653e-2628'))
    write('orientation.json',{'assertions':COUNT,
       'scaled_root_displacement':v.str(100),
       'scaled_root_displacement_bounds':[v.lower().str(100),v.upper().str(100)],
       'source_transport_upper':transport.str(60),
       'smooth_linearization_upper':linear.str(60),
       'Green_majorant_upper':green.str(60),'total_transport_upper':D.str(60),
       'original_window_coordinate':coordinate.str(100),
       'independent_unpaired_parent_checked_same_window':True,
       'positive_determinant_one_chart':True,
       'all_actual_returns_left_of_new_mediant':True,
       'condition':'same original all-return Wphys localization, complete Green and literal-source transport suppliers',
       'new_corridor_or_Farey_computation':False,
       'same_side_pairs_excluded':False,'uniqueness_claimed':False,
       'Lean_verification_claimed':False})



def full_cross():
    ctx.prec=20000
    owner=HERE.parent
    first=json.loads((owner/'source448.json').read_text())
    second=read('source448.json')
    def complete(data,key,errkey,inputpath):
        check(data['input_sha256'] == hashlib.sha256(inputpath.read_bytes()).hexdigest())
        check(len(data[errkey]) == 4)
        radius=max(arb(data['analytic_radius']).upper(),
             sum((arb(x).upper() for x in data[errkey].values()),arb(0)).upper())
        finite=arb(data[key])
        check(finite.rad() >= arb(data['arithmetic_radius']).upper())
        return finite+arb(0,radius)
    J1=complete(first,'approximation','error_components',owner/'input.json')
    J2=complete(second,'finite_approx','debits',HERE/'input.json')
    check(J1.overlaps(J2))
    p=read('parent.json')
    index,places=int(p['smooth_floor']),p['smooth_floor_places']
    C=ball(F(2*index+1,2*10**places))+arb(0,ball(F(1,2*10**places)).upper())
    Esm=max(arb(p['complete_smooth_error']).upper(),
        sum((arb(x).upper() for x in p['smooth_error_parts']),arb(0)).upper())
    R1=C-J1+arb(0,Esm)
    R2=C-J2+arb(0,Esm)
    check(R1.overlaps(R2))
    check(R1 > 0 and R2 > 0)
    signed1=json.loads((owner/'signed.json').read_text())
    signed2=read('signed.json')
    check(signed1['source_sha256'] == hashlib.sha256((owner/'source448.json').read_bytes()).hexdigest())
    check(arb(signed1['F']).contains(R1))
    check(arb(signed2['conditional_F']).contains(R2))
    for R in (R1,R2):
        check(arb('9.42589562686172935e-102') < R < arb('9.42589562686172936e-102'))
    write('full_cross.json',{'assertions':COUNT,'full_source_intervals_overlap':True,
        'fresh_residual_intervals_overlap':True,'source_input_digests_match':True,
        'reported_residuals_contain_fresh_floor_source_reconstruction':True,
        'common_strict_bracket':['9.42589562686172935e-102','9.42589562686172936e-102'],
        'owner_cutoff_bits':first['K_bits'],'scalar_cutoff_bits':second['cut_bits'],
        'owner_source_sha256':hashlib.sha256((owner/'source448.json').read_bytes()).hexdigest(),
        'scalar_source_sha256':hashlib.sha256((HERE/'source448.json').read_bytes()).hexdigest(),
        'no_grid_rerun':True,'Lean_verification_claimed':False})


if __name__ == '__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=('parent','plan','source','compare','finite_checks','pre_cross','orientation','full_cross'))
    mode=ap.parse_args().mode
    globals()[mode]()
