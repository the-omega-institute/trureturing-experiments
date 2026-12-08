"""Complete signed residual at the unchanged original rational source anchor.

Supporting directed arithmetic for the explicitly conditional Green identity.
Python >=3.12 and python-flint 0.8.0; no Lean/kernel claim.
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
ROOT = Path(__file__).resolve().parent.parent
OUT = Path(__file__).resolve().parent
COUNT = 0


def check(value):
    global COUNT
    assert value
    COUNT += 1


def load_script(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def ball(value):
    value = F(value)
    return arb(value.numerator)/value.denominator


def read(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def acquire():
    ctx.prec = 40000
    original = read(ROOT/'r502/input.json')
    strip = read(ROOT/'r504/farey_strip.json')
    anchor = F(*(int(v) for v in strip['mediant']))
    check(anchor == F(1804291403399633590034050282026922489,
                      5940351590484009179166703843844291013))
    b, d = original['b'], original['d']
    check((b, d, original['sigma']) == (1000, 2001, 1))
    pp, prev, qc, rc, mint = (int(original[k]) for k in
        ('chart_P', 'chart_Pprev', 'chart_q', 'chart_r', 'chart_integer'))
    check(prev*qc-pp*rc == 1)
    Qc = qc+rc*anchor
    yr = mint+(pp+prev*anchor)/Qc
    S = yr.denominator
    A = yr.numerator % S
    check(S == qc*anchor.denominator+rc*anchor.numerator)
    check(math.gcd(A, S) == 1)
    check(yr.numerator//S == mint)
    vr = 1/yr
    ar = -2*vr*(F(d)/(d+2*vr)+F(b)/(b+vr))
    check(ar == -2*(1/(yr+F(2,d))+1/(yr+F(1,b))))
    inp = {**original, 'A': str(A), 'S': str(S),
           'a_num': str(ar.numerator), 'a_den': str(ar.denominator),
           'y_num': str(yr.numerator), 'y_den': str(S),
           's_num': str(anchor.numerator), 's_den': str(anchor.denominator),
           'upstream_r502_input_sha256': sha(ROOT/'r502/input.json'),
           'upstream_r504_strip_sha256': sha(ROOT/'r504/farey_strip.json')}
    (OUT/'input.json').write_text(json.dumps(inp, indent=2)+'\n')
    old = load_script('r503_transport', ROOT/'r503/transport.py')
    T, lam, Y, alpha = old.original_parent()
    check(0 < T < 2)
    check(abs(Y*(ball(yr)-(Y-alpha))) < 1)
    Csm = old.smooth(ball(yr), T, lam)
    y = ball(yr)
    v = 1/y
    c, Q = b+v, d+2*v
    B = b*d/(c*Q)
    z = v/(d*c)
    A2 = (2*v/d).log1p()+v/c*(1+(z-arb(b)/d)*(arb(1)/2+z/3+z*z/4)
                             -T*(arb(b)/d).sqrt()/(1+(1-z).sqrt())**2)
    check(Csm.overlaps((y.log()-lam+A2)/(B*v*v)))
    CI = 293*arb(4).zeta()/3125
    C3 = 45*arb(4).zeta()/192+5*CI/6
    rho = arb(1)/(4*b*(2*b-1))
    EA = v**4/(5*arb(b)**4*d**3*(1-rho))
    Esm = EA/(B*v*v)+CI*v*v+C3*v**3/b
    check(Esm < arb('4.84e-5265'))
    check(Csm.rad() < arb('1e-6768'))
    data = {'bits': ctx.prec, 'input_sha256': sha(OUT/'input.json'),
            'Csm': Csm.str(220), 'Csm_actual_arithmetic_radius': Csm.rad().str(25),
            'Esm': Esm.str(35), 'T': T.str(35),
            'lambda': lam.str(35), 'log10_Y': (lam/arb(10).log()).str(50),
            'Qc': ball(Qc).str(80), 'log10_Qc': (ball(Qc).log()/arb(10).log()).str(50),
            'original_window_coordinate': (Y*(y-(Y-alpha))).str(100),
            'y_numerator_digits': len(str(yr.numerator)),
            'y_denominator_digits': len(str(S)),
            'green_error_components': {'front': (EA/(B*v*v)).str(30),
                'second': (CI*v*v).str(30), 'third': (C3*v**3/b).str(30)},
            'supporting_assertions': COUNT,
            'condition': '|F(y)-(Csm(y)-J(y,a(y)))|<=Esm(y), original fixed height and chart'}
    (OUT/'smooth.json').write_text(json.dumps(data, indent=2)+'\n')
    print(json.dumps(data), flush=True)


def exact_checks():
    ctx.prec = 2048
    inp = read(OUT/'input.json')
    flat = load_script('r501_flatten', ROOT/'r501/flattened_laplace.py')
    A, S = int(inp['A']), int(inp['S'])
    ar = F(int(inp['a_num']), int(inp['a_den']))
    y = F(int(inp['y_num']), int(inp['y_den']))
    anchor = F(int(inp['s_num']), int(inp['s_den']))
    qc, rc = int(inp['chart_q']), int(inp['chart_r'])
    pp, prev = int(inp['chart_P']), int(inp['chart_Pprev'])
    yy = lambda u: int(inp['chart_integer'])+(pp+prev*u)/(qc+rc*u)
    check(yy(anchor) == y)
    check(y-int(y) == F(A,S))
    for hh in (F(-1,10**80), F(1,10**80), F(1,10**100)):
        check(yy(anchor+hh)-y == hh/((qc+rc*anchor)*(qc+rc*(anchor+hh))))
    for n in (1,2,3,8,19,41):
        evaluator = flat.Evaluator(n, A, S)
        for t in (arb(1)/3, arb(7)/11, arb(2)**-80):
            values = evaluator.flattened(t)
            for i,j in flat.IX:
                direct = sum(((-k*t).exp()*ball(F((k*A)%S,S))**i*k**j
                    /math.factorial(i)/math.factorial(j) for k in range(n)), arb(0))
                check(values[flat.INDEX[i,j]].overlaps(direct))
            # The full primitive and a deliberately visible coefficient also
            # test its 1/3 normalization; the actual a is kept in exact input.
            for aa in (ball(ar), arb(-1), arb(1)):
                direct = arb(0)
                for k in range(n):
                    u = ball(F((k*A)%S,S))
                    b2, b3 = u*u-u+arb(1)/6, u**3-3*u*u/2+u/2
                    direct += (-k*t).exp()*(k*b2-aa*b3/3)
                check(flat.extract(values,aa).overlaps(direct))
    # Complete-series reference values detect a duplicated Laplace factor 1/2.
    # The period sums give Phi(0)=zeta(2)/6 and Phi(1/2)=-zeta(2)/48.
    for numerator,denominator,target in ((0,1,arb.pi()**2/36),
                                         (1,2,-arb.pi()**2/288)):
        cutoff,hh,left,right,errors,_ = flat.schedule(numerator,denominator,arb(0),64)
        evaluator = flat.Evaluator(cutoff+1,numerator,denominator)
        value = arb(0)
        for j in range(-left,right+1):
            t = (j*hh).exp()
            value += hh*t**3*flat.extract(evaluator.flattened(t),arb(0))/2
        error = sum(errors.values(),arb(0))
        check((value+arb(0,error.upper())).overlaps(target))
        check(not (value/2+arb(0,error.upper())).overlaps(target))
    result = {'supporting_assertions': COUNT, 'input_sha256': sha(OUT/'input.json'),
              'actual_phase_finite_checks': True, 'full_primitive_factor': '1/3',
              'no_Lean_verification': True}
    (OUT/'exact_checks.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))


def compare():
    ctx.prec = 20000
    inp, smooth, source = (read(OUT/p) for p in ('input.json','smooth.json','source320.json'))
    check(smooth['input_sha256'] == sha(OUT/'input.json'))
    check(source['input_sha256'] == sha(OUT/'input.json'))
    Csm, Esm = arb(smooth['Csm']), arb(smooth['Esm'])
    finite = arb(source['approximation'])
    analytic = arb(source['analytic_radius'])
    check(len(source['error_components']) == 4)
    J = finite+arb(0,analytic.upper())
    # Serialized finite/smooth balls include original arithmetic and decimal
    # radii. Never substitute only their printed midpoint.
    residual = Csm-J+arb(0,Esm.upper())
    Qc = F(int(inp['chart_q']))+int(inp['chart_r'])*F(int(inp['s_num']),int(inp['s_den']))
    w = arb.pi()**2/(24*arb(int(inp['S']))**3)
    scaled = ball(Qc)**3*residual
    check(residual < -w)
    check(scaled < 0)
    qanchor = int(inp['s_den'])
    old = read(ROOT/'r504/farey_strip.json')
    r = F(int(inp['s_num']),qanchor)
    lo,hi = (F(*(int(v) for v in p)) for p in old['corridor'])
    rhoL,rhoR = r-lo,hi-r
    W,C = arb.pi()**2/24,7*arb.pi()**2/162
    Astar = (arb(old['log10_Astar'])*arb(10).log()).exp()
    slope = Astar-arb(97)*W/32
    Dq = 2*(1+arb(qanchor).log())+(2*arb(qanchor).log()+1)/qanchor
    Lambda = qanchor*(slope-Dq)-qanchor*ball(rhoL)/2-C*qanchor**4*ball(rhoL)**2
    check(slope-Dq-C*qanchor**3*ball(rhoR)**2 > 0)
    check(Lambda > 1)
    d_lower = -scaled.upper()
    check(d_lower > 1)
    check(scaled < -W)
    check(slope > 0)
    # d>1 while exp(-Lambda-1)/q<1 already suffices. The exact
    # logarithmic margin is reported as well, without exponentiating Lambda.
    log_depth_margin = d_lower.log()+Lambda+1+arb(qanchor).log()
    check(log_depth_margin > 0)
    check(residual > arb('-1e-79'))
    result = {'scope':'written conditional mathematics; supporting directed arithmetic only',
              'input_sha256':sha(OUT/'input.json'),
              'source_sha256':sha(OUT/'source320.json'),
              'F':residual.str(100),'E':scaled.str(80),
              'F_sign':-1,'original_cubic_window':w.str(50),
              'F_over_original_window':(residual/w).str(50),
              'log10_negative_graph_depth_lower':(d_lower.log()/arb(10).log()).str(50),
              'log10_Lambda':(Lambda.log()/arb(10).log()).str(50),
              'log10_log_depth_cap_margin':(log_depth_margin.log()/arb(10).log()).str(50),
              'strict_original_straddling_exclusion':True,
              'strict_original_depth_exclusion':True,
              'root_segment_strip_excludes_straddling_without_cusp':True,
              'root_segment_range_width':W.str(35),
              'original_height_unchanged':True,
              'same_side_pairs_excluded':False,'irrational_roots_all_excluded':False,
              'uniqueness_claimed':False,'Lean_verification_claimed':False,
              'all_original_error_terms_retained':True,
              'supporting_assertions':COUNT,
              'condition':smooth['condition']}
    reviewed_input = read(OUT/'review/input.json')
    for key in ('A','S','a_num','a_den','y_num','y_den','chart_P',
                'chart_Pprev','chart_q','chart_r','chart_integer','s_num','s_den'):
        check(int(inp[key]) == int(reviewed_input[key]))
    reviewed_parent = read(OUT/'review/parent.json')
    check(Csm.overlaps(arb(reviewed_parent['Csm'])))
    check(Esm.overlaps(arb(reviewed_parent['complete_smooth_error'])))
    reviewed_source = read(OUT/'review/source320.json')
    reviewed_J = arb(reviewed_source['finite_approx'])+arb(0,arb(reviewed_source['analytic_radius']).upper())
    check(J.overlaps(reviewed_J))
    reviewed_F = Csm-reviewed_J+arb(0,Esm.upper())
    check(reviewed_F < -w)
    check(reviewed_F.overlaps(residual))
    readable_lo, readable_hi = arb('-6.36624074150067220e-82'), arb('-6.36624074150067217e-82')
    for enclosure in (residual, reviewed_F):
        check(readable_lo < enclosure < readable_hi)
    result['independent_input_fields_agree'] = True
    result['independent_smooth_and_complete_source_overlap'] = True
    result['both_acquisitions_exclude_straddling'] = True
    result['independent_F_using_owner_smooth'] = reviewed_F.str(100)
    result['common_outward_F_bracket'] = ['-6.36624074150067220e-82','-6.36624074150067217e-82']
    result['supporting_assertions'] = COUNT
    (OUT/'signed.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result),flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=('acquire','test','compare'))
    args = ap.parse_args()
    {'acquire':acquire, 'test':exact_checks, 'compare':compare}[args.mode]()
