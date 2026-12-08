"""Transport a complete actual anchor source and locate its exact Farey cell.

Directed arithmetic for written conditional mathematics, Python>=3.12,
python-flint==0.8.0. No Lean/kernel or actual-root uniqueness claim.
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
ROOT = Path(__file__).resolve().parent.parent
OUT = Path(__file__).resolve().parent
COUNT = 0

def check(p):
    global COUNT
    assert p
    COUNT += 1

def load(path):
    spec = importlib.util.spec_from_file_location('rh510_'+path.stem, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def read(path):
    return json.loads(path.read_text())

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def ball(x):
    x = F(x)
    return arb(x.numerator)/x.denominator

def rat(x):
    return [str(x.numerator), str(x.denominator)]

def fraction(x):
    return F(*(int(t) for t in x))

def integer(x):
    z = x.unique_fmpz()
    check(z is not None)
    return int(z)

def source_ball(path, inp_path):
    item = read(path)
    if 'input_sha256' in item:
        check(item['input_sha256'] == sha(inp_path))
    else:
        check(read(inp_path.parent/'parent.json')['input_sha256'] == sha(inp_path))
        original = read(ROOT/'r509/input.json')
        paired = read(inp_path)
        for key in ('A','S','a_num','a_den','y_num','y_den','chart_P',
                    'chart_Pprev','chart_q','chart_r','chart_integer','s_num','s_den'):
            check(int(original[key]) == int(paired[key]))
    finite = arb(item.get('approximation', item.get('finite_approx')))
    terms = item.get('error_components', item.get('debits'))
    check(len(terms) == 4)
    components = sum((arb(v) for v in terms.values()), arb(0))
    published = arb(item['analytic_radius'])
    # Both supplied enclosures cover the same total. Take the larger upper
    # endpoint, including every rounding radius and every analytic component.
    radius = max(components.upper(), published.upper())
    check(radius > 0)
    return finite+arb(0, radius), radius

def regression_tests(cell):
    begin = COUNT
    for denom in range(6, 30):
        for j in range(1, denom-1):
            lo, hi = F(j, denom), F(j+1, denom)
            a,c,p,q,_ = cell(lo, hi)
            check(p*c-a*q == 1)
            check(lo <= F(a+p,c+q) <= hi)
            for v in range(1, c+q):
                check(math.ceil(lo*v) > math.floor(hi*v))
    # Compare exact uniform exclusion with exhaustive finite rotations.
    for lo,hi in ((F(303,1000),F(304,1000)),
                  (F(27,100),F(29,100)),(F(4,11),F(3,8))):
        a,c,p,q,_ = cell(lo,hi)
        nu = min(c*lo-a,p-q*hi)
        R = c+q
        distances=[]
        for j in range(1,R):
            # No integer falls inside j*[lo,hi]. Its nearest distance is
            # attained at an endpoint; enumerate only this small fixture.
            check(math.ceil(j*lo) > math.floor(j*hi))
            distances += [j*lo-math.floor(j*lo),math.ceil(j*hi)-j*hi]
        check(min(distances) == nu)
    # Offset inversion works for both signs and a nonzero chart slope.
    for q in range(2,14):
        r=q-1
        for s in (F(2,7), F(3,5)):
            for h in (F(-1,1000), F(1,10**4), F(3,10**7)):
                D0=q+r*s
                y=lambda u:F(1+u,q+r*u)
                dy=y(s+h)-y(s)
                check(dy == h/(D0*(D0+r*h)))
                v=10**30*dy
                check(v*D0**2/(10**30-v*r*D0) == h)
    return COUNT-begin

def main():
    ctx.prec=40000
    old=load(ROOT/'r503/transport.py')
    farey=load(ROOT/'r504/farey_strip.py')
    inp=read(ROOT/'r509/input.json')
    anchor=F(int(inp['s_num']),int(inp['s_den']))
    qc,rc,pp,prev,mi=(int(inp[k]) for k in
        ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer'))
    check(prev*qc-pp*rc == 1 and 0 <= rc < qc)
    check((inp['b'],inp['d'],inp['sigma']) == (1000,2001,1))
    yy=lambda u:mi+F(pp+prev*u,qc+rc*u)
    y0=F(int(inp['y_num']),int(inp['y_den']))
    check(yy(anchor) == y0)
    check(y0.denominator == anchor.denominator*qc+anchor.numerator*rc)
    ar=F(int(inp['a_num']),int(inp['a_den']))
    check(ar == -2*(1/(y0+F(2,2001))+1/(y0+F(1,1000))))
    print('reconstructing original parent',flush=True)
    T,lam,Y,alpha=old.original_parent()
    check(0 < T < 2 and Y > arb(5000).exp() and abs(alpha) < arb('.01'))
    z0=Y-alpha
    check(abs(Y*(ball(y0)-z0)) < 1)
    C0=old.smooth(ball(y0),T,lam)
    smooth=read(ROOT/'r509/smooth.json')
    check(smooth['input_sha256'] == sha(ROOT/'r509/input.json'))
    check(arb(smooth['Csm']).contains(C0))
    review=read(ROOT/'r509/review/parent.json')
    scale=arb(10)**review['smooth_floor_places']
    k=int(review['smooth_floor'])
    check(arb(k)/scale < C0 < arb(k+1)/scale)
    # Retain the actual finite smooth ball's full serialization radius.
    C0=arb(smooth['Csm'])
    tr,lin,green,derivative,fullgreen=old.uniform_bounds(T,lam,Y)
    debit=tr+lin+green
    oldlo,oldhi=(fraction(t) for t in read(ROOT/'r504/farey_strip.json')['corridor'])
    certs=[]
    for src,ip in ((ROOT/'r509/source320.json',ROOT/'r509/input.json'),
                   (ROOT/'r509/review/source320.json',ROOT/'r509/review/input.json')):
        J,radius=source_ball(src,ip)
        v=J-C0+arb(0,debit.upper())
        check(v>0)
        D0=ball(qc+rc*anchor)
        den=Y-v*rc*D0
        check(den>0)
        offset=v*D0**2/den
        power=400
        low=integer((offset.lower()*2**power).floor())-1
        high=integer((offset.upper()*2**power).ceil())+1
        lo,hi=anchor+F(low,2**power),anchor+F(high,2**power)
        check(ball(F(low,2**power)) < offset < ball(F(high,2**power)))
        check(oldlo<anchor<lo<hi<oldhi)
        endpoint=[]
        margins=[]
        endpoint_bounds=[]
        for u in (lo,hi):
            check(abs(Y*(ball(yy(u))-z0))<1)
            forward=Y*ball(yy(u)-y0)
            check(forward<v if u==lo else forward>v)
            # Direct C evaluation supplies endpoint signs independent of
            # linearization. J transport and the complete Green bound stay.
            residual=old.smooth(ball(yy(u)),T,lam)-J+arb(0,(tr+green).upper())
            check(residual<0 if u==lo else residual>0)
            endpoint.append(residual.str(90))
            endpoint_bounds.append([residual.lower().str(90),residual.upper().str(90)])
            margins.append((-residual.upper() if u==lo else residual.lower()).str(70))
        certs.append({'source':str(src.relative_to(ROOT)),
            'source_sha256':sha(src),'source_analytic_radius':radius.str(50),
            'complete_source':J.str(130),'scaled_physical_displacement':v.str(100),
            'dyadic_offset_power':power,'dyadic_offset_lower':str(low),
            'dyadic_offset_upper':str(high),'chart_offset':offset.str(100),
            'corridor':[rat(lo),rat(hi)],'width':ball(hi-lo).str(60),
            'width_over_r503':ball((hi-lo)/(oldhi-oldlo)).str(60),
            'conditional_endpoint_F':endpoint,
            'conditional_endpoint_F_bounds':endpoint_bounds,
            'conditional_endpoint_F_signs':[-1,1],
            'conditional_endpoint_F_margin_lower':margins})
        print('transport',certs[-1]['source'],certs[-1]['width'],flush=True)
    # The scalar acquisition yields the narrower fully directed interval.
    lo,hi=(fraction(t) for t in certs[1]['corridor'])
    a,c,p,q,steps=farey.enclosing_cell(lo,hi)
    mediant=F(a+p,c+q)
    check(F(a,c)<lo<mediant<hi<F(p,q))
    check(p*c-a*q==1 and mediant.denominator==c+q)
    R=c+q
    nu=min(c*lo-a,p-q*hi)
    Kmin=max(R,math.floor(1/nu))
    check(0<nu<F(1,2) and F(1,Kmin+1)<nu)
    check(Kmin==R or F(1,Kmin)>=nu)
    al,be=F(p,q)-lo,F(p,q)-hi
    ds=q*al
    C=math.floor(1/ds)
    W,B0=arb.pi()**2/24,arb(97)/32
    terms=[2*(1+(arb(q)/2).log()),(2*arb(q).log()+1)/q,
           abs((1+ball(be).log())/q),ball(al),
           (4+B0*ball(al))*W*q**3*ball(al)**2]
    loss=sum(terms,arb(0))
    cap=integer(loss.upper().ceil())
    check(arb(cap-1)<loss<cap)
    Astar=3*Y*qc/4
    cusp=2*arb(C).log()-2+C*(Astar-cap)
    rotation=R*Astar-R*(Astar+1).log()-R*(B0*W+arb(1)/2+R)
    check(rotation>cusp>0 and Astar>Kmin)
    # Reuse the same anchor's complete source for the NEW mediant. This
    # gives a sign test, not an illicit transfer of the old cusp window.
    J,_=source_ball(ROOT/'r509/review/source320.json',ROOT/'r509/review/input.json')
    ym=yy(mediant)
    fm=old.smooth(ball(ym),T,lam)-J+arb(0,(tr+green).upper())
    check(ym.denominator==mediant.denominator*qc+mediant.numerator*rc)
    wm=W/arb(ym.denominator)**3
    print('new mediant F',fm.str(80),flush=True)
    regression_count=regression_tests(farey.enclosing_cell)
    result={'scope':'written conditional mathematics; no Lean/kernel verification',
       'condition':'same complete Green, original-height and all-return window suppliers',
       'source_input_sha256':sha(ROOT/'r509/input.json'),
       'old_corridor_sha256':sha(ROOT/'r504/farey_strip.json'),
       'fixed_parent':{'b':1000,'d':2001,'sigma':1,'T':T.str(60)},
       'anchor':rat(anchor),'source_transport_debit':tr.str(50),
       'smooth_linearization_debit':lin.str(50),'green_majorant':green.str(50),
       'complete_Green_error':fullgreen.str(50),
       'derivative_minus_Y':derivative.str(40),'certificates':certs,
       'farey_left':rat(F(a,c)),'farey_right':rat(F(p,q)),
       'mediant':rat(mediant),'sharp_minimum_denominator':str(R),
       'common_Farey_decisions':steps,'uniform_exclusion_distance':rat(nu),
       'minimal_admissible_K':str(Kmin),'dstar':rat(ds),'C':str(C),
       'complete_loss_terms':[t.str(70) for t in terms],
       'complete_loss':loss.str(90),'loss_cap':cap,'R_over_C':ball(F(R,C)).str(60),
       'log10_negative_log_cusp':(cusp.log()/arb(10).log()).str(60),
       'log10_negative_log_rotation':(rotation.log()/arb(10).log()).str(60),
       'new_mediant_transported_F':fm.str(100),
       'new_mediant_F_bounds':[fm.lower().str(90),fm.upper().str(90)],
       'new_mediant_straddling_width':wm.str(60),
       'new_mediant_sign_resolved':bool(fm<0 or fm>0),
       'supporting_assertions':COUNT,'finite_regression_assertions':regression_count,
       'new_source_grid_run':False,'uniqueness_claimed':False,
       'verified_Lean_milestone_delta':0}
    (OUT/'transport_cell.json').write_text(json.dumps(result,indent=2)+'\n')
    for key in ('farey_left','farey_right','mediant','sharp_minimum_denominator',
                'complete_loss','loss_cap','R_over_C','log10_negative_log_cusp',
                'log10_negative_log_rotation','new_mediant_sign_resolved','supporting_assertions'):
        print(key,result[key],flush=True)

if __name__=='__main__':
    main()
