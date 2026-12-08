"""Independent fixed-height anchor reconstruction and scalar-source consumer.

Python >=3.12, python-flint 0.8.0. All physical conclusions retain the
complete Green supplier; this program is supporting directed arithmetic.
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
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ANCHOR = F(1804291403399633590034050282026922489,
           5940351590484009179166703843844291013)
COUNT = 0


def check(value):
    global COUNT
    assert value
    COUNT += 1


def integer(value):
    result = value.unique_fmpz()
    assert result is not None, value
    return int(result)


def ball(value):
    value = F(value)
    return arb(value.numerator)/value.denominator


def acquire():
    ctx.prec = 40000
    source_bytes = (ROOT/'r502/input.json').read_bytes()
    chart = json.loads(source_bytes)
    b, d = 1000, 2001
    qc, rc, pp, pm, mint = (int(chart[k]) for k in
        ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer'))
    check(pm*qc-pp*rc == 1)
    check(0 <= rc < qc)
    check(chart['b'] == b and chart['d'] == d and chart['sigma'] == 1)
    Qc = qc+rc*ANCHOR
    y = mint+(pp+pm*ANCHOR)/Qc
    A, S = y.numerator % y.denominator, y.denominator
    check(S == ANCHOR.denominator*qc+ANCHOR.numerator*rc)
    check(math.gcd(A,S) == 1)
    v = 1/y
    aa = -2*v*(F(d)/(d+2*v)+F(b)/(b+v))
    check(aa == -2*(1/(y+F(2,d))+1/(y+F(1,b))))
    check(-1 < aa < 0)
    data = {k:str(v) for k,v in {
        'A':A,'S':S,'y_num':y.numerator,'y_den':S,
        'a_num':aa.numerator,'a_den':aa.denominator,
        'chart_P':pp,'chart_Pprev':pm,'chart_q':qc,'chart_r':rc,
        'chart_integer':mint,'s_num':ANCHOR.numerator,
        's_den':ANCHOR.denominator}.items()}
    data.update({'b':b,'d':d,'sigma':1})
    input_bytes = (json.dumps(data,indent=2)+'\n').encode()
    (HERE/'input.json').write_bytes(input_bytes)
    pi = arb.pi()

    def cotangent_sum(a,q):
        # Every term is evaluated directly: no j,q-j pairing is shared.
        return sum((arb((a*j)%q)/q*(pi*j/q).cot()
                    for j in range(1,q)),arb(0))

    vdb, vbd = cotangent_sum(d,b), cotangent_sum(b,d)
    p = arb(d)/b
    kap = (2*pi).log()-arb.const_euler()
    T = ((1-p)*p.log()/2+(p+1)*kap/2-pi*(vdb+vbd)/(2*b))/p.sqrt()
    lam = -1+(1-b)*kap/2+(b+d)*p.log()/2-pi*(vdb-vbd)/2
    Y = lam.exp()
    alpha = arb(1)/b+arb(3)/(2*d)-T/(4*arb(b*d).sqrt())
    yy = ball(y)
    vv = 1/yy
    cc, qq = b+vv,d+2*vv
    B = arb(b*d)/(cc*qq)
    z = vv/(d*cc)
    A2 = (2*vv/d).log1p()+vv/cc*(1+(z-arb(b)/d)*(arb(1)/2+z/3+z*z/4)
                    -T*(arb(b)/d).sqrt()/(1+(1-z).sqrt())**2)
    Csm = (yy.log()-lam+A2)/(B*vv**2)
    zz4 = pi**4/90
    CI = 293*zz4/3125
    C3 = 45*zz4/192+5*CI/6
    rho = arb(1)/(4*b*(2*b-1))
    EA = vv**4/(5*arb(b)**4*d**3*(1-rho))
    Eparts = (EA/(B*vv**2),CI*vv**2,C3*vv**3/b)
    Esm = sum(Eparts,arb(0))
    w = pi*pi/(24*arb(S)**3)
    check(0 < T < 2)
    check(abs(Y*(yy-(Y-alpha))) < 1)
    check(abs(yy-Y) < 1)
    check(Esm > 0 and Esm < w/1000)
    # Two independently written smooth formulas, including the physical y.
    U = yy+arb(2)/d
    R = 1+(z-arb(b)/d)*(arb(1)/2+z/3+z*z/4)-T*(arb(b)/d).sqrt()/(1+(1-z).sqrt())**2
    alternative = (yy+arb(1)/b)*U*(U.log()-lam)+U*R/b
    check(alternative.overlaps(Csm))
    places = 4037
    index = integer((Csm*arb(10)**places).floor())
    # Rational finite source checks using the actual phase and coefficients.
    ev = evaluator()
    rational_cases = 0
    for N in (2,3,5,8,13,24):
        for t in (F(1,2), F(2,3)):
            found = ev.scalar(A,S,N,aa,lambda c:t**c,F)
            actual = sum(((k*(F((k*A)%S,S)**2-F((k*A)%S,S)+F(1,6))
                     -aa*(F((k*A)%S,S)**3-F(3,2)*F((k*A)%S,S)**2+F((k*A)%S,S)/2)/3)*t**k
                       for k in range(1,N)), F(0))
            check(found == actual)
            rational_cases += 1
    # Negative controls exercise the literal physical coefficient and B3/3.
    check(aa != -2*v*(F(1999)/(1999+2*v)+F(b)/(b+v)))
    check(y != F(A,S))
    out = {'input_r502_sha256':hashlib.sha256(source_bytes).hexdigest(),
        'input_sha256':hashlib.sha256(input_bytes).hexdigest(),
        'anchor':[str(ANCHOR.numerator),str(ANCHOR.denominator)],
        'y_numerator_digits':len(str(y.numerator)),
        'y_denominator_digits':len(str(S)),
        'bits':ctx.prec,'unpaired_cotangent_terms':b+d-2,
        'source_exact_comparisons':rational_cases,
        'smooth_floor_places':places,'smooth_floor':str(index),
        'smooth_floor_sha256':hashlib.sha256(str(index).encode()).hexdigest(),
        'smooth_arithmetic_radius':Csm.rad().str(30),
        'complete_smooth_error':Esm.str(40),
        'smooth_error_parts':[v.str(40) for v in Eparts],
        'pair_window':w.str(40),'Csm':Csm.str(160),
        'Qc':ball(Qc).str(40),'T':T.str(40),
        'log10_Y':(lam/arb(10).log()).str(45),
        'rational_mean':(1/(6*arb(S)**2)).str(40),
        'assertions':COUNT,
        'condition':'|F(y)-(Csm-J)|<=Esm, unchanged complete physical Green supplier'}
    (HERE/'parent.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k!='smooth_floor'}),flush=True)


def evaluator():
    path = ROOT/'r501/review/scalar_flatten.py'
    spec = importlib.util.spec_from_file_location('scalar_source',path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def source():
    evaluator().run(HERE/'input.json',HERE/'source320.json',320,2048)


def compare():
    ctx.prec = 18000
    p = json.loads((HERE/'parent.json').read_text())
    s = json.loads((HERE/'source320.json').read_text())
    raw_input = (HERE/'input.json').read_bytes()
    check(hashlib.sha256(raw_input).hexdigest() == p['input_sha256'])
    index,places = int(p['smooth_floor']),p['smooth_floor_places']
    scale = arb(10)**places
    smooth = arb(2*index+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    finite = arb(s['finite_approx'])
    analytic = arb(s['analytic_radius'])
    check(finite.rad() > arb(s['arithmetic_radius']))
    full_source = finite+arb(0,analytic.upper())
    residual = smooth-full_source+arb(0,arb(p['complete_smooth_error']).upper())
    w = arb(p['pair_window'])
    check(residual > 0 or residual < -w)
    # The depth cap exp(-Lambda-1)/q_anchor is <1 under Lambda>1.
    # The complete graph residual uses Qc^3, without a chart-derivative factor.
    chart = json.loads(raw_input)
    Qc = F(int(chart['chart_q']))+F(int(chart['chart_r']))*ANCHOR
    E = ball(Qc)**3*residual
    check(abs(E) > 1)
    W = arb.pi()**2/24
    check(abs(E) > W)
    # Algebra of the two barriers, with a variable positive B retained.
    # If m'=-B*m and g'=A+B*(g-Phi), these are the exact derivatives
    # of m*(g-mPhi) and m*(g-MPhi). No derivative of Phi is needed.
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
    out = {'conditional_F':residual.str(70),
        'conditional_E':E.str(70),
        'complete_source':full_source.str(160),
        'source_analytic_radius':s['analytic_radius'],
        'source_original_arithmetic_radius':s['arithmetic_radius'],
        'source_serialized_arithmetic_radius':finite.rad().str(40),
        'finite_serialization_contains_original_radius':True,
        'source_four_analytic_errors':s['debits'],
        'pair_window':p['pair_window'],
        'strict_sign':1 if residual>0 else -1,
        'necessary_straddling_window_excluded':True,
        'root_segment_strip_excluded':True,
        'root_segment_strip_bound':W.str(40),
        'root_segment_strip_hypotheses':'same actual g, Phi in [mPhi,MPhi], g\'=A+B*(g-Phi), A>Astar>B0*(MPhi-mPhi), 0<B<B0, two actual endpoint zeros',
        'barrier_derivatives':['(m*(g-mPhi))\'=m*(A-B*(Phi-mPhi))','(m*(g-MPhi))\'=m*(A+B*(MPhi-Phi))'],
        'barrier_algebra_checks':180,
        'depth_cap_excluded_given_original_Lambda_gt_one':True,
        'log10_abs_E':(abs(E).log()/arb(10).log()).str(60),
        'F_over_cubic_window':(residual/w).str(60),
        'condition':p['condition'],
        'uniqueness_claimed':False,'Lean_verification_claimed':False,
        'assertions':COUNT}
    (HERE/'signed.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out),flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('mode',choices=('parent','source','compare'))
    args = parser.parse_args()
    {'parent':acquire,'source':source,'compare':compare}[args.mode]()
