"""Transport complete signed source data through a positive chart displacement.

Python >=3.12, python-flint 0.8.0. All actual-return statements depend on
the original Green and all-return-window suppliers; no Lean claim.
"""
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


def rat(value):
    return [str(value.numerator), str(value.denominator)]


def fraction(value):
    return F(*(int(t) for t in value))


def integer(value):
    result = value.unique_fmpz()
    check(result is not None)
    return int(result)


def source(path, inp):
    data = read(path)
    check(data['input_sha256'] == sha(inp))
    finite = arb(data.get('approximation', data.get('finite_approx')))
    check(finite.rad() >= arb(data['arithmetic_radius']).upper())
    parts = data.get('error_components', data.get('debits'))
    check(len(parts) == 4)
    radius = max(arb(data['analytic_radius']).upper(),
        sum((arb(v).upper() for v in parts.values()), arb(0)).upper())
    check(radius > 0)
    return finite+arb(0, radius), radius


def main():
    ctx.prec = 40000
    parent = load('same_parent', ROOT/'r503/transport.py')
    geometry = load('farey_geometry', ROOT/'r504/farey_strip.py')
    regression = load('finite_regression', ROOT/'r510/transport_cell.py')
    inp = read(ROOT/'r513/input.json')
    other = read(ROOT/'r513/review/input.json')
    for key in ('A','S','a_num','a_den','y_num','y_den','chart_P',
                'chart_Pprev','chart_q','chart_r','chart_integer','s_num','s_den'):
        check(int(inp[key]) == int(other[key]))
    anchor = F(int(inp['s_num']), int(inp['s_den']))
    qc,rc,pp,prev,mi = (int(inp[k]) for k in
        ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer'))
    check(prev*qc-pp*rc == 1 and 0 <= rc < qc)
    check((inp['b'],inp['d'],inp['sigma']) == (1000,2001,1))
    yy = lambda u: mi+F(pp+prev*u,qc+rc*u)
    y0 = F(int(inp['y_num']),int(inp['y_den']))
    check(yy(anchor) == y0)
    check(y0.denominator == anchor.denominator*qc+anchor.numerator*rc)
    check(F(int(inp['a_num']),int(inp['a_den'])) ==
          -2*(1/(y0+F(2,2001))+1/(y0+F(1,1000))))
    old = read(ROOT/'r512/transport_cell.json')
    oldlo,oldhi = [fraction(t) for t in old['certificates'][1]['corridor']]
    check(oldlo < anchor < oldhi)
    print('reconstructing unchanged cotangent parent', flush=True)
    T,lam,Y,alpha = parent.original_parent()
    check(0 < T < 2 and Y > arb(5000).exp() and abs(alpha) < arb('.01'))
    z0 = Y-alpha
    check(abs(Y*(ball(y0)-z0)) < 1)
    fresh_C0 = parent.smooth(ball(y0),T,lam)
    smooth = read(ROOT/'r513/smooth.json')
    check(smooth['input_sha256'] == sha(ROOT/'r513/input.json'))
    scale = arb(10)**smooth['smooth_floor_places']
    k = int(smooth['smooth_floor'])
    check(arb(k)/scale < fresh_C0 < arb(k+1)/scale)
    C0 = arb(2*k+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    check(C0.contains(fresh_C0))
    tr,lin,green,derivative,fullgreen = parent.uniform_bounds(T,lam,Y)
    debit = tr+lin+green
    D0 = ball(qc+rc*anchor)
    certs = []
    sources = []
    for src,ip in ((ROOT/'r513/source576.json',ROOT/'r513/input.json'),
                   (ROOT/'r513/review/source640.json',ROOT/'r513/review/input.json')):
        J,radius = source(src,ip)
        sources.append(J)
        v = J-C0+arb(0,debit.upper())
        check(v > 0)
        denominator = Y-v*rc*D0
        check(denominator > 0)
        offset = v*D0**2/denominator
        check(offset > 0)
        power = 760
        low = integer((offset.lower()*2**power).floor())-1
        high = integer((offset.upper()*2**power).ceil())+1
        lo,hi = anchor+F(low,2**power),anchor+F(high,2**power)
        check(ball(F(low,2**power)) < offset < ball(F(high,2**power)))
        check(oldlo < anchor < lo < hi < oldhi)
        ends,margins = [],[]
        for u in (lo,hi):
            check(abs(Y*(ball(yy(u))-z0)) < 1)
            forward = Y*ball(yy(u)-y0)
            check(forward < v if u == lo else forward > v)
            residual = parent.smooth(ball(yy(u)),T,lam)-J+arb(0,(tr+green).upper())
            check(residual < 0 if u == lo else residual > 0)
            ends.append([residual.lower().str(90),residual.upper().str(90)])
            margins.append((-residual.upper() if u == lo else residual.lower()).str(70))
        certs.append({'source':str(src.relative_to(ROOT)),
            'source_sha256':sha(src),'source_analytic_radius':radius.str(60),
            'complete_source':J.str(180),'scaled_physical_displacement':v.str(140),
            'dyadic_offset_power':power,'dyadic_offset_lower':str(low),
            'dyadic_offset_upper':str(high),'chart_offset':offset.str(140),
            'corridor':[rat(lo),rat(hi)],'width':ball(hi-lo).str(70),
            'width_over_r512':ball((hi-lo)/(oldhi-oldlo)).str(70),
            'conditional_endpoint_F_bounds':ends,'conditional_endpoint_F_signs':[-1,1],
            'conditional_endpoint_F_margin_lower':margins})
        print('corridor', certs[-1]['source'], certs[-1]['width'], flush=True)
    check(sources[0].overlaps(sources[1]))
    lo,hi = [fraction(t) for t in certs[1]['corridor']]
    a,c,p,q,steps = geometry.enclosing_cell(lo,hi)
    mediant = F(a+p,c+q)
    check(F(a,c) < lo < mediant < hi < F(p,q))
    check(p*c-a*q == 1 and mediant.denominator == c+q)
    R = c+q
    nu = min(c*lo-a,p-q*hi)
    Kmin = max(R,math.floor(1/nu))
    check(0 < nu < F(1,2) and F(1,Kmin+1) < nu)
    check(Kmin == R or F(1,Kmin) >= nu)
    al,be = F(p,q)-lo,F(p,q)-hi
    ds = q*al
    C = math.floor(1/ds)
    check(F(C) <= 1/ds < C+1)
    W,B0 = arb.pi()**2/24,arb(97)/32
    terms = [2*(1+(arb(q)/2).log()), (2*arb(q).log()+1)/q,
        abs((1+ball(be).log())/q),ball(al),
        (4+B0*ball(al))*W*q**3*ball(al)**2]
    loss = sum(terms,arb(0))
    cap = integer(loss.upper().ceil())
    check(arb(cap-1) < loss < cap)
    Astar = 3*Y*qc/4
    cusp = 2*arb(C).log()-2+C*(Astar-cap)
    rotation = R*Astar-R*(Astar+1).log()-R*(B0*W+arb(1)/2+R)
    check(rotation > cusp > 0 and Astar > Kmin)
    ym = yy(mediant)
    check(ym.denominator == mediant.denominator*qc+mediant.numerator*rc)
    fm = parent.smooth(ball(ym),T,lam)-sources[1]+arb(0,(tr+green).upper())
    wm = W/arb(ym.denominator)**3
    # Diagnose the new window without assuming any sign at this new point.
    sign_resolved = bool(fm < 0 or fm > 0)
    contains_window = bool(fm.lower() < -wm and fm.upper() > 0)
    regression_count = regression.regression_tests(geometry.enclosing_cell)
    result = {'scope':'written conditional mathematics; no Lean/kernel verification',
        'condition':'same original-height Green reconstruction and all-return window suppliers',
        'repo_input':'a29cce98edc46a8b38cd830509def3a5deb8b0d9',
        'source_input_sha256':sha(ROOT/'r513/input.json'),
        'old_corridor_sha256':sha(ROOT/'r512/transport_cell.json'),
        'fixed_parent':{'b':1000,'d':2001,'sigma':1,'T':T.str(60)},
        'anchor':rat(anchor),'source_transport_debit':tr.str(60),
        'smooth_linearization_debit':lin.str(60),'green_majorant':green.str(60),
        'complete_Green_error':fullgreen.str(60),'derivative_minus_Y':derivative.str(40),
        'certificates':certs,'farey_left':rat(F(a,c)),'farey_right':rat(F(p,q)),
        'mediant':rat(mediant),'sharp_minimum_denominator':str(R),
        'common_Farey_decisions':steps,'uniform_exclusion_distance':rat(nu),
        'minimal_admissible_K':str(Kmin),'dstar':rat(ds),'C':str(C),
        'complete_loss_terms':[t.str(80) for t in terms],
        'complete_loss':loss.str(100),'loss_cap':cap,'R_over_C':ball(F(R,C)).str(70),
        'log10_negative_log_cusp':(cusp.log()/arb(10).log()).str(70),
        'log10_negative_log_rotation':(rotation.log()/arb(10).log()).str(70),
        'new_mediant_transported_F_bounds':[fm.lower().str(100),fm.upper().str(100)],
        'new_mediant_straddling_width':wm.str(70),
        'new_mediant_sign_resolved':sign_resolved,
        'new_mediant_enclosure_contains_full_straddling_window':contains_window,
        'owner_assertions':COUNT,'finite_regression_assertions':regression_count,
        'new_source_grid_run':False,'uniqueness_claimed':False,
        'verified_Lean_milestone_delta':0}
    (OUT/'transport_cell.json').write_text(json.dumps(result,indent=2)+'\n')
    for key in ('farey_left','farey_right','mediant','sharp_minimum_denominator',
                'complete_loss','loss_cap','R_over_C','log10_negative_log_cusp',
                'log10_negative_log_rotation','new_mediant_sign_resolved',
                'new_mediant_enclosure_contains_full_straddling_window','owner_assertions'):
        print(key,result[key],flush=True)
    print('regression_assertions',regression_count,flush=True)


if __name__ == '__main__':
    main()
