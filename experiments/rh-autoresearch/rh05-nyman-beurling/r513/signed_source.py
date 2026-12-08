"""Complete fixed-height source acquisition at the next exact Farey anchor.

Python >=3.12, python-flint 0.8.0. Directed arithmetic supports the
written complete-Green premise; no Lean/kernel verification is claimed.
"""
import argparse
import hashlib
import importlib.util
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
OUT = Path(__file__).resolve().parent
ROOT = OUT.parent
ANCHOR = F(432470209545662863195465782854503629702867120264280530876318288333,
           1423841565875108368796574640518230414196867538883443347706572044213)
COUNT = 0


def check(value):
    global COUNT
    assert value
    COUNT += 1


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ball(value):
    value = F(value)
    return arb(value.numerator)/value.denominator


def save(name, data):
    (OUT/name).write_text(json.dumps(data, indent=2)+'\n')
    if name != 'input.json':
        print(json.dumps({k:v for k,v in data.items() if k != 'smooth_floor'}), flush=True)


def acquire():
    ctx.prec = 40000
    original = read(ROOT/'r502/input.json')
    previous = read(ROOT/'r512/transport_cell.json')
    check(ANCHOR == F(*(int(v) for v in previous['mediant'])))
    lo, hi = [F(*(int(v) for v in x)) for x in previous['certificates'][1]['corridor']]
    check(lo < ANCHOR < hi)
    b,d = original['b'],original['d']
    check((b,d,original['sigma']) == (1000,2001,1))
    pp,pm,qc,rc,mint = (int(original[k]) for k in
        ('chart_P','chart_Pprev','chart_q','chart_r','chart_integer'))
    check(pm*qc-pp*rc == 1)
    check(0 <= rc < qc)
    Qc = qc+rc*ANCHOR
    yr = mint+(pp+pm*ANCHOR)/Qc
    A,S = yr.numerator % yr.denominator,yr.denominator
    check(S == qc*ANCHOR.denominator+rc*ANCHOR.numerator)
    check(math.gcd(A,S) == 1)
    aa = -2*(1/(yr+F(2,d))+1/(yr+F(1,b)))
    check(-1 < aa < 0)
    inp = {**original,'A':str(A),'S':str(S),
        'y_num':str(yr.numerator),'y_den':str(S),
        'a_num':str(aa.numerator),'a_den':str(aa.denominator),
        's_num':str(ANCHOR.numerator),'s_den':str(ANCHOR.denominator),
        'upstream_r502_input_sha256':sha(ROOT/'r502/input.json'),
        'upstream_r512_corridor_sha256':sha(ROOT/'r512/transport_cell.json')}
    save('input.json',inp)
    transport = load('original_parent',ROOT/'r503/transport.py')
    T,lam,Y,alpha = transport.original_parent()
    y = ball(yr)
    check(abs(Y*(y-(Y-alpha))) < 1)
    Csm = transport.smooth(y,T,lam)
    v = 1/y
    B = b*d/((b+v)*(d+2*v))
    CI = 293*arb(4).zeta()/3125
    C3 = 45*arb(4).zeta()/192+5*CI/6
    rho = arb(1)/(4*b*(2*b-1))
    EA = v**4/(5*arb(b)**4*d**3*(1-rho))
    parts = [EA/(B*v*v),CI*v*v,C3*v**3/b]
    Esm = sum(parts,arb(0))
    w = arb.pi()**2/(24*arb(S)**3)
    check(0 < Esm < w/1000)
    check(Csm.rad() < arb('1e-6768'))
    places = 4037
    index = (Csm*arb(10)**places).floor().unique_fmpz()
    check(index is not None)
    save('smooth.json',{'bits':ctx.prec,'input_sha256':sha(OUT/'input.json'),
        'Csm':Csm.str(220),'smooth_floor':str(index),'smooth_floor_places':places,
        'smooth_arithmetic_radius':Csm.rad().str(35),
        'complete_Green_error':Esm.str(60),
        'Green_error_components':[x.str(60) for x in parts],
        'T':T.str(60),'log10_Y':(lam/arb(10).log()).str(60),
        'Qc':ball(Qc).str(70),'rational_cubic_window':w.str(60),
        'original_window_coordinate':(Y*(y-(Y-alpha))).str(80),
        'y_numerator_digits':len(str(yr.numerator)),
        'y_denominator_digits':len(str(S)),'assertions':COUNT,
        'condition':'same original fixed height/chart and |F-(Csm-J)|<=Esm'} )
    flat = load('flat_schedule',ROOT/'r501/flattened_laplace.py')
    ctx.prec = 2048
    K,h,M,R,errors,details = flat.schedule(A,S,ball(aa),576)
    print(json.dumps({'p':576,'bits':2048,'h':h.str(30),**details,
        'analytic_radius':sum(errors.values(),arb(0)).str(40),
        'levels':len(flat.Evaluator(K+1,A,S).levels)}),flush=True)


def source():
    flat = load('flat_source',ROOT/'r501/flattened_laplace.py')
    flat.run(OUT/'input.json',OUT/'source576.json',576,2048)


def test():
    # Reuse exact phase, mixed-coefficient, B3/3 and Laplace-1/2 checks,
    # on this round's new input, without changing an upstream test source.
    old = load('anchor_tests',ROOT/'r509/signed_anchor.py')
    old.OUT = OUT
    old.exact_checks()


def compare():
    ctx.prec = 20000
    inp,smooth,src = [read(OUT/p) for p in
        ('input.json','smooth.json','source576.json')]
    check(src['input_sha256'] == smooth['input_sha256'] == sha(OUT/'input.json'))
    check(src['p'] == 576 and src['bits'] == 2048)
    check(len(src['error_components']) == 4)
    finite = arb(src['approximation'])
    check(finite.rad() >= arb(src['arithmetic_radius']).upper())
    # A printed sum can round below the sum of printed component bounds.
    analytic = max(arb(src['analytic_radius']).upper(),
        sum((arb(v).upper() for v in src['error_components'].values()),arb(0)).upper())
    J = finite+arb(0,analytic)
    Csm = arb(smooth['Csm'])
    scale = arb(10)**smooth['smooth_floor_places']
    idx = int(smooth['smooth_floor'])
    certified_smooth = arb(2*idx+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    check(certified_smooth.overlaps(Csm))
    Esm = max(arb(smooth['complete_Green_error']).upper(),
        sum((arb(x).upper() for x in smooth['Green_error_components']),arb(0)).upper())
    residual = Csm-J+arb(0,Esm)
    w = arb.pi()**2/(24*arb(int(inp['S']))**3)
    qc,rc = int(inp['chart_q']),int(inp['chart_r'])
    Qc = ball(qc+rc*ANCHOR)
    E = Qc**3*residual
    check(residual > 0 or residual < -w)
    check(abs(E) > arb.pi()**2/24)
    check(residual.upper()-residual.lower() < arb(2)**-576)
    save('signed.json',{'scope':'conditional written mathematics; no Lean/kernel verification',
        'input_sha256':sha(OUT/'input.json'),'source_sha256':sha(OUT/'source576.json'),
        'F':residual.str(150),'F_bounds':[residual.lower().str(150),residual.upper().str(150)],
        'E':E.str(100),'sign':1 if residual>0 else -1,
        'complete_source':J.str(175),'analytic_radius_used':analytic.str(45),
        'finite_serialized_radius':finite.rad().str(35),
        'finite_original_arithmetic_radius':src['arithmetic_radius'],
        'all_four_source_errors':src['error_components'],
        'complete_Green_error_used':Esm.str(45),'cubic_window':w.str(60),
        'F_over_window':(residual/w).str(90),
        'root_segment_strip_excludes_straddling':True,
        'same_side_pairs_excluded':False,'all_irrational_roots_excluded':False,
        'uniqueness_claimed':False,'Lean_verification_claimed':False,
        'condition':smooth['condition'],'assertions':COUNT})


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('mode',choices=('acquire','source','test','compare'))
    args = ap.parse_args()
    {'acquire':acquire,'source':source,'test':test,'compare':compare}[args.mode]()
