"""Independent complete-source acquisition at the unchanged original-height chart.

Directed arithmetic supports written conditional mathematics, not Lean verification.
Python >=3.12, python-flint 0.8.0.
"""
import argparse
import hashlib
import importlib.util
import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ANCHOR = F(432470209545662863195465782854503629702867120264280530876318288333,
           1423841565875108368796574640518230414196867538883443347706572044213)
P = 640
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


def read(name):
    return json.loads((HERE/name).read_text())


def write(name, obj):
    (HERE/name).write_text(json.dumps(obj, indent=2)+'\n')
    print(json.dumps({k:v for k,v in obj.items() if k!='smooth_floor'}), flush=True)


def ball(v):
    v = F(v)
    return arb(v.numerator)/v.denominator


def parent():
    m = load('original_unpaired_parent', ROOT/'r509/review/anchor_review.py')
    m.HERE, m.ANCHOR = HERE, ANCHOR
    m.acquire()


def plan():
    ctx.prec = 2048
    ev = load('independent_scalar', ROOT/'r501/review/scalar_flatten.py')
    inp = read('input.json')
    A, S = int(inp['A']), int(inp['S'])
    lm,rn,cut,errors = ev.bounds(A,S,P)
    ds = ev.cf_digits(A,S)
    write('plan.json', {'p':P,'bits':ctx.prec,'h':f'1/{(P+16)//8}',
        'left':lm,'right':rn,'nodes':lm+rn+1,'cut_bits':cut.bit_length()-1,
        'levels':len(ev.levels(A,S,cut+1)), 'CF_length':len(ds),
        'CF_digit_sum':sum(ds),
        'complete_analytic_radius':sum(errors.values(),arb(0)).str(60),
        'debits':{k:v.str(60) for k,v in errors.items()}})


def source():
    ctx.prec = 2048
    ev = load('independent_scalar', ROOT/'r501/review/scalar_flatten.py')
    raw = (HERE/'input.json').read_bytes()
    inp = json.loads(raw)
    A,S = int(inp['A']),int(inp['S'])
    aa = F(int(inp['a_num']),int(inp['a_den']))
    yy = F(int(inp['y_num']),int(inp['y_den']))
    check(aa == -2*(1/(yy+F(2,2001))+1/(yy+F(1,1000))))
    check(yy-int(yy) == F(A,S))
    check(-1 < aa < 0)
    lm,rn,cut,errors = ev.bounds(A,S,P)
    h = arb(8)/(P+16)
    coeff = ball(aa)
    acc = arb(0)
    start = time.perf_counter()
    for j in range(-lm,rn+1):
        t = (j*h).exp()
        value = ev.scalar(A,S,cut+1,coeff,lambda c:(-c*t).exp(),arb,
                          lambda c:(-c*t).expm1())
        acc += h*t**3*value/2
    analytic = sum(errors.values(),arb(0))
    check(acc.rad()+analytic < arb(2)**-P)
    printed = acc.str(260)
    check(arb(printed).contains(acc))
    write('source640.json', {'p':P,'bits':ctx.prec,'left':lm,'right':rn,
        'h':'1/82','nodes':lm+rn+1,'levels':len(ev.levels(A,S,cut+1)),
        'cut_bits':cut.bit_length()-1,'seconds':time.perf_counter()-start,
        'input_sha256':hashlib.sha256(raw).hexdigest(),
        'finite_approx':printed,'arithmetic_radius':acc.rad().str(60),
        'serialized_arithmetic_radius':arb(printed).rad().str(60),
        'analytic_radius':analytic.str(60),
        'debits':{k:v.str(60) for k,v in errors.items()},
        'supporting_assertions':COUNT})


def compare():
    ctx.prec = 20000
    p,s,inp = read('parent.json'),read('source640.json'),read('input.json')
    digest = hashlib.sha256((HERE/'input.json').read_bytes()).hexdigest()
    check(digest == p['input_sha256'] == s['input_sha256'])
    index,places = int(p['smooth_floor']),p['smooth_floor_places']
    smooth = ball(F(2*index+1,2*10**places))+arb(0,ball(F(1,2*10**places)).upper())
    finite = arb(s['finite_approx'])
    check(finite.rad() >= arb(s['arithmetic_radius']).upper())
    check(len(s['debits']) == 4)
    components = sum((arb(x).upper() for x in s['debits'].values()),arb(0))
    debit = max(components.upper(),arb(s['analytic_radius']).upper())
    J = finite+arb(0,debit)
    physical = sum((arb(x).upper() for x in p['smooth_error_parts']),arb(0))
    Esm = max(arb(p['complete_smooth_error']).upper(),physical.upper())
    residual = smooth-J+arb(0,Esm)
    Qc = F(int(inp['chart_q']))+F(int(inp['chart_r']))*ANCHOR
    E = ball(Qc)**3*residual
    w = arb.pi()**2/(24*arb(int(inp['S']))**3)
    W = arb.pi()**2/24
    check(residual > 0 or residual < -w)
    check(abs(E)>W)
    check(F(int(inp['S'])) == ANCHOR.denominator*Qc)
    check(abs(E)>1)
    # Preserve the exact variable integrating factor rather than freezing B.
    for B in (F(1,7),F(2),F(27,7)):
        for phi in (F(-1),F(-3,4),F(0),F(11,8),F(2)):
            for g in (F(-17,3),F(0),F(19,2)):
                A,m,mPhi,MPhi,B0,Astar = F(14),F(3,5),F(-1),F(2),F(4),F(13)
                gp = A+B*(g-phi)
                lower = -B*m*(g-mPhi)+m*gp
                upper = -B*m*(g-MPhi)+m*gp
                check(lower == m*(A-B*(phi-mPhi)))
                check(upper == m*(A+B*(MPhi-phi)))
                check(lower > m*(Astar-B0*(MPhi-mPhi)) > 0)
                check(upper > 0)
    write('signed.json', {'scope':'conditional written mathematics; no Lean/kernel verification',
        'input_sha256':digest,'anchor':[str(ANCHOR.numerator),str(ANCHOR.denominator)],
        'conditional_F':residual.str(200),
        'F_bounds':[residual.lower().str(200),residual.upper().str(200)],
        'conditional_E':E.str(100),'full_source':J.str(250),
        'sign':1 if residual>0 else -1,
        'pair_window':w.str(70),'F_over_cubic_window':(residual/w).str(100),
        'log10_abs_E':(abs(E).log()/arb(10).log()).str(80),
        'source_complete_analytic_debit':debit.str(70),
        'source_serialized_arithmetic_radius':finite.rad().str(60),
        'complete_Green_error':Esm.str(60),
        'necessary_straddling_window_excluded':True,'root_segment_strip_excluded':True,
        'same_side_pairs_excluded':False,'uniqueness_claimed':False,
        'Lean_verification_claimed':False,'assertions':COUNT,'condition':p['condition']})


def finite_checks():
    ev = load('independent_scalar', ROOT/'r501/review/scalar_flatten.py')
    for S in range(1,9):
        for A in range(S):
            for N in (1,2,7,19):
                for aa in (F(-1),F(0),F(1)):
                    q=F(3,5)
                    value = ev.scalar(A,S,N,aa,lambda c:q**c,F)
                    direct = F(0)
                    for n in range(1,N):
                        z=F(n*A%S,S)
                        direct += (n*(z*z-z+F(1,6))
                            -aa*(z**3-F(3,2)*z*z+z/2)/3)*q**n
                    check(value == direct)
    write('finite_checks.json', {'exact_assertions':COUNT,
        'scope':'S1..8,all A,N1/2/7/19,a=-1/0/1,q=3/5',
        'Lean_verification_claimed':False})


def orientation():
    ctx.prec = 20000
    p,s = read('parent.json'),read('source640.json')
    original = json.loads((ROOT/'r512/transport_cell.json').read_text())
    finite = arb(s['finite_approx'])
    debit = max(arb(s['analytic_radius']).upper(),
        sum((arb(v).upper() for v in s['debits'].values()),arb(0)).upper())
    J = finite+arb(0,debit)
    index,places = int(p['smooth_floor']),p['smooth_floor_places']
    C = ball(F(2*index+1,2*10**places))+arb(0,ball(F(1,2*10**places)).upper())
    transport = arb(original['source_transport_debit']).upper()
    linear = arb(original['smooth_linearization_debit']).upper()
    green = arb(original['green_majorant']).upper()
    D = (transport+linear+green).upper()
    v = J-C+arb(0,D)
    check(0 < D < arb('2.653e-2628'))
    check(v > 0 or v < 0)
    inp = read('input.json')
    qc,rc = int(inp['chart_q']),int(inp['chart_r'])
    check(0 <= rc < qc)
    check(qc+rc*ANCHOR > 0)
    check(int(inp['chart_Pprev'])*qc-int(inp['chart_P'])*rc == 1)
    lo,hi = [F(*(int(v) for v in x)) for x in original['certificates'][1]['corridor']]
    check(0 < lo < ANCHOR < hi < 1)
    check(qc+rc*lo > 0)
    check(qc+rc*hi > 0)
    sign = read('signed.json')['sign']
    check((v < 0 and sign == 1) or (v > 0 and sign == -1))
    write('orientation.json', {'assertions':COUNT,
        'scaled_root_displacement':v.str(190),
        'scaled_root_displacement_bounds':[v.lower().str(190),v.upper().str(190)],
        'source_transport_upper':transport.str(60),
        'smooth_linearization_upper':linear.str(60),
        'Green_majorant_upper':green.str(60),'total_transport_upper':D.str(60),
        'positive_determinant_one_chart':True,
        'old_corridor_strictly_inside_unit_cylinder':True,
        'Qc_positive_on_entire_old_corridor':True,
        'all_actual_returns_side':'left' if v<0 else 'right',
        'condition':'same original all-return Wphys localization, complete Green and literal-source transport suppliers',
        'same_side_pairs_excluded':False,'uniqueness_claimed':False,
        'Lean_verification_claimed':False})


def pre_cross():
    ctx.prec = 20000
    own = read('input.json')
    producer = json.loads((HERE.parent/'input.json').read_text())
    for k in ('A','S','a_num','a_den','y_num','y_den','chart_P',
              'chart_Pprev','chart_q','chart_r','chart_integer','s_num','s_den'):
        check(int(own[k]) == int(producer[k]))
    parent = read('parent.json')
    smooth = json.loads((HERE.parent/'smooth.json').read_text())
    check(smooth['smooth_floor_places'] == parent['smooth_floor_places'])
    check(smooth['smooth_floor'] == parent['smooth_floor'])
    check(len(smooth['Green_error_components']) == len(parent['smooth_error_parts']) == 3)
    for x,y in zip(smooth['Green_error_components'],parent['smooth_error_parts'],strict=True):
        check(arb(x).overlaps(arb(y)))
    check(arb(smooth['Csm']).overlaps(arb(parent['Csm'])))
    check(arb(smooth['complete_Green_error']).overlaps(arb(parent['complete_smooth_error'])))
    write('pre_cross.json', {'assertions':COUNT,'all13_exact_inputs_agree':True,
        'smooth_floor_exact_equality':True,'floor_places':smooth['smooth_floor_places'],
        'smooth_serialized_intervals_overlap':True,'Green_parts_overlap':3,
        'Green_total_overlap':True,'source_grid_repeated':False})


def full_cross():
    ctx.prec = 20000
    owner = HERE.parent
    first = json.loads((owner/'source576.json').read_text())
    second = read('source640.json')
    def complete(data, key, errkey, inputpath):
        check(data['input_sha256'] == hashlib.sha256(inputpath.read_bytes()).hexdigest())
        check(len(data[errkey]) == 4)
        radius = max(arb(data['analytic_radius']).upper(),
            sum((arb(v).upper() for v in data[errkey].values()),arb(0)).upper())
        finite = arb(data[key])
        check(finite.rad() >= arb(data['arithmetic_radius']).upper())
        return finite+arb(0,radius)
    J1 = complete(first,'approximation','error_components',owner/'input.json')
    J2 = complete(second,'finite_approx','debits',HERE/'input.json')
    check(J1.overlaps(J2))
    parent = read('parent.json')
    index,places = int(parent['smooth_floor']),parent['smooth_floor_places']
    C = ball(F(2*index+1,2*10**places))+arb(0,ball(F(1,2*10**places)).upper())
    Esm = max(arb(parent['complete_smooth_error']).upper(),
        sum((arb(x).upper() for x in parent['smooth_error_parts']),arb(0)).upper())
    R1,R2 = C-J1+arb(0,Esm),C-J2+arb(0,Esm)
    check(R1.overlaps(R2))
    check((R1 > 0 and R2 > 0) or (R1 < 0 and R2 < 0))
    signed1 = json.loads((owner/'signed.json').read_text())
    signed2 = read('signed.json')
    check(signed1['source_sha256'] == hashlib.sha256((owner/'source576.json').read_bytes()).hexdigest())
    check(arb(signed1['F']).contains(R1))
    check(arb(signed2['conditional_F']).contains(R2))
    scale = arb(10)**176
    low = (min(R1.lower(),R2.lower())*scale).floor().unique_fmpz()
    high = (max(R1.upper(),R2.upper())*scale).ceil().unique_fmpz()
    check(low is not None and high is not None)
    for R in (R1,R2):
        check(ball(F(int(low),10**176)) < R < ball(F(int(high),10**176)))
    write('full_cross.json', {'assertions':COUNT,'full_source_intervals_overlap':True,
        'fresh_residual_intervals_overlap':True,'source_input_digests_match':True,
        'reported_residuals_contain_fresh_floor_source_reconstruction':True,
        'common_strict_bracket_integer_numerators':[str(low),str(high)],
        'common_strict_bracket_denominator_power10':176,
        'owner_cutoff_bits':first['K_bits'],'scalar_cutoff_bits':second['cut_bits'],
        'owner_source_sha256':hashlib.sha256((owner/'source576.json').read_bytes()).hexdigest(),
        'scalar_source_sha256':hashlib.sha256((HERE/'source640.json').read_bytes()).hexdigest(),
        'no_grid_rerun':True,'Lean_verification_claimed':False})


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('mode',choices=('parent','plan','source','compare','finite_checks','orientation',
                                  'pre_cross','full_cross'))
    globals()[ap.parse_args().mode]()
