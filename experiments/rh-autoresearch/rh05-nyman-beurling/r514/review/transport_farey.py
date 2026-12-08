"""Independent full-source transport through a signed chart displacement.

Directed arithmetic supports written conditional mathematics. No Lean,
kernel acceptance, existence or uniqueness of actual returns is claimed.
"""
import hashlib
import importlib.util
import json
import math
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
COUNT = 0


def check(value):
    global COUNT
    assert value
    COUNT += 1


def aq(value):
    value = Q(value)
    return arb(value.numerator)/value.denominator


def qp(value):
    return Q(*(int(v) for v in value))


def pair(value):
    return [str(value.numerator), str(value.denominator)]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def integer(value):
    z = value.unique_fmpz()
    check(z is not None)
    return int(z)


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    started = time.perf_counter()
    ctx.prec = 40000
    ip = ROOT/'r513/review/input.json'
    pp = ROOT/'r513/review/parent.json'
    sp = ROOT/'r513/review/source640.json'
    inp, prior, source = [json.loads(p.read_text()) for p in (ip, pp, sp)]
    check(prior['input_sha256'] == source['input_sha256'] == sha(ip))
    b, d = 1000, 2001
    check((inp['b'], inp['d'], inp['sigma']) == (b, d, 1))
    anchor = Q(int(inp['s_num']), int(inp['s_den']))
    qc, rc, P, Pm, mi = [int(inp[k]) for k in
        ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer')]
    check(Pm*qc-P*rc == 1 and 0 <= rc < qc)
    chart = lambda u: mi+(P+Pm*u)/(qc+rc*u)
    q0 = qc+rc*anchor
    y0q = chart(anchor)
    check(y0q == Q(int(inp['y_num']), int(inp['y_den'])))
    check(y0q.denominator == anchor.denominator*qc+anchor.numerator*rc)
    check(Q(int(inp['a_num']), int(inp['a_den'])) ==
          -2*(1/(y0q+Q(2,d))+1/(y0q+Q(1,b))))
    pi = arb.pi()
    def cotangent(a, q):
        return sum((arb((a*j)%q)/q*(pi*j/q).cot()
                    for j in range(1, q)), arb(0))
    Vdb, Vbd = cotangent(d,b), cotangent(b,d)
    kappa = (2*pi).log()-arb.const_euler()
    p = arb(d)/b
    T = ((1-p)*p.log()/2+(p+1)*kappa/2-pi*(Vdb+Vbd)/(2*b))/p.sqrt()
    lam = -1+(1-b)*kappa/2+(b+d)*p.log()/2-pi*(Vdb-Vbd)/2
    Y = lam.exp()
    alpha = arb(1)/b+arb(3)/(2*d)-T/(4*arb(b*d).sqrt())
    check(0 < T < 2 and Y > arb(5000).exp())
    check(abs(alpha)+1/Y < 1)
    check(abs(Y*(aq(y0q)-(Y-alpha))) < 1)
    # Wphys lies in Y+[-1,1]. Recheck the uniform smooth derivative
    # bound from its explicit formula, symbolically canceling the large Y.
    ys = Y+arb(0,1)
    Us = ys+arb(2)/d
    zs = 1/(d*(b*ys+1))
    sq = (1-zs).sqrt()
    fs = arb(1)/2+zs/3+zs*zs/4
    Rs = 1+(zs-arb(b)/d)*fs-T*(arb(b)/d).sqrt()/(1+sq)**2
    Rz = fs+(zs-arb(b)/d)*(arb(1)/3+zs/2)-T*(arb(b)/d).sqrt()/(sq*(1+sq)**3)
    zp = -b/(d*(b*ys+1)**2)
    logu = ((ys-Y+arb(2)/d)/Y).log1p()
    derivative_minus_Y = (2*ys+arb(1)/b+arb(2)/d)*logu+(ys-Y)+arb(1)/b+Rs/b+Us*Rz*zp/b
    check(abs(Rs) < 5 and abs(Rz) < 5)
    check(abs(derivative_minus_Y) < 12)
    coefficient = -2*(1/(ys+arb(2)/d)+1/(ys+arb(1)/b))
    coefficient_derivative = 2*(1/(ys+arb(2)/d)**2+1/(ys+arb(1)/b)**2)
    check(abs(coefficient) < 8/Y and abs(coefficient_derivative) < 16/Y**2)
    scale = arb(10)**prior['smooth_floor_places']
    k = int(prior['smooth_floor'])
    C0 = arb(2*k+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    finite = arb(source['finite_approx'])
    check(finite.rad() >= arb(source['arithmetic_radius']).upper())
    check(len(source['debits']) == 4)
    analytic = max(arb(source['analytic_radius']).upper(),
        sum((arb(v).upper() for v in source['debits'].values()), arb(0)).upper())
    jlo, jhi = finite.lower()-analytic, finite.upper()+analytic
    transport = 2/Y*(3+(Y/2).log())
    green = 4/Y**2
    # All three complete physical terms are bounded uniformly using y>=Y/2.
    vb = 2/Y
    B = b*d/((b+vb)*(d+2*vb))
    CI = 293*arb(4).zeta()/3125
    C3 = 45*arb(4).zeta()/192+5*CI/6
    rho = arb(1)/(4*b*(2*b-1))
    EA = vb**4/(5*arb(b)**4*d**3*(1-rho))
    physical_parts = [EA/(B*vb**2), CI*vb**2, C3*vb**3/b]
    check(sum(physical_parts,arb(0)) < green)
    rhslo = jlo-C0.upper()-(transport+green).upper()
    rhshi = jhi-C0.lower()+(transport+green).upper()
    check(0 < rhslo < rhshi)
    # Positive displacement: divide the lower bound by the larger factor.
    vlo = rhslo/(1+12/Y)
    vhi = rhshi/(1-12/Y)
    check(0 < vlo < vhi)
    check(Y-vhi*rc*aq(q0) > 0 and Y-vlo*rc*aq(q0) > 0)
    ulo = vlo*aq(q0*q0)/(Y-vlo*rc*aq(q0))
    uhi = vhi*aq(q0*q0)/(Y-vhi*rc*aq(q0))
    bits = 768
    dlo = integer((ulo.lower()*2**bits).floor())-1
    dhi = integer((uhi.upper()*2**bits).ceil())+1
    lo, hi = anchor+Q(dlo,2**bits), anchor+Q(dhi,2**bits)
    check(aq(lo-anchor) < ulo < uhi < aq(hi-anchor))
    check(0 < anchor < lo < hi < 1)
    old = json.loads((ROOT/'r512/review/certificate.json').read_text())
    oldlo, oldhi = map(qp, old['corridor'])
    check(oldlo < lo < hi < oldhi)

    def smooth(y):
        v = 1/y
        c, dd = b+v,d+2*v
        B = b*d/(c*dd)
        z = v/(d*c)
        R = 1+(z-arb(b)/d)*(arb(1)/2+z/3+z*z/4)-T*(arb(b)/d).sqrt()/(1+(1-z).sqrt())**2
        A2 = (2*v/d).log1p()+v*R/c
        return (y.log()-lam+A2)/(B*v*v)

    check(arb(k)/scale < smooth(aq(y0q)) < arb(k+1)/scale)
    margins, windows, endpoint_bounds = [], [], []
    for i,u in enumerate((lo,hi)):
        yy = aq(chart(u))
        windows.append((Y*(yy-(Y-alpha))).str(90))
        check(abs(Y*(yy-(Y-alpha))) < 1)
        cc = smooth(yy)
        low = cc.lower()-jhi-(transport+green).upper()
        high = cc.upper()-jlo+(transport+green).upper()
        check(high < 0 if i == 0 else low > 0)
        margins.append((-high.upper() if i==0 else low.lower()).str(60))
        endpoint_bounds.append([low.str(90), high.str(90)])
        dy = chart(u)-y0q
        check(dy == (u-anchor)/((qc+rc*u)*q0))
        check(u-anchor == dy*q0*q0/(1-dy*q0*rc))

    farey = load('previous_independent_farey',ROOT/'r510/review/transport_farey.py')
    left,right,med,jumps = farey.narrowest_farey(lo,hi)
    check(left < lo < med < hi < right)
    check(right.numerator*left.denominator-left.numerator*right.denominator == 1)
    Rden = med.denominator
    check(Rden == left.denominator+right.denominator)
    nu = min(left.denominator*lo-left.numerator,right.numerator-right.denominator*hi)
    check(0 < nu < Q(1,2))
    K = max(Rden,int(1/nu))
    check(Q(1,K+1) < nu and (K == Rden or Q(1,K) >= nu))
    aa, bb = right-lo,right-hi
    ds = right.denominator*aa
    C = int(1/ds)
    qr = arb(right.denominator)
    W,B0 = pi*pi/24,arb(97)/32
    parts = [2*(1+(qr/2).log()),(2*qr.log()+1)/qr,
        abs((1+aq(bb).log())/qr),aq(aa),(4+B0*aq(aa))*W*qr**3*aq(aa)**2]
    loss = sum(parts,arb(0))
    cap = integer(loss.ceil())
    check(cap-1 < loss < cap)
    Astar = arb(3)*Y*qc/4
    cusp = 2*arb(C).log()-2+C*(Astar-cap)
    rotation = Rden*Astar-Rden*(Astar+1).log()-Rden*(B0*W+arb(1)/2+Rden)
    check(rotation > cusp > 0 and Astar > K)
    ym = chart(med)
    cm = smooth(aq(ym))
    mlo = cm.lower()-jhi-(transport+green).upper()
    mhi = cm.upper()-jlo+(transport+green).upper()
    wm = W/arb(ym.denominator)**3
    check(ym.denominator == med.denominator*qc+med.numerator*rc)
    check(mlo < -wm < 0 < mhi)

    begin = COUNT
    for den in range(3,18):
        for num in range(1,den):
            xx = Q(num,den)
            l,h = xx-Q(1,1000),xx+Q(1,1000)
            ll,rr,mm,_ = farey.narrowest_farey(l,h)
            best = None
            for j in range(1,mm.denominator):
                n = int(l*j)+1
                check(n > h*j)
                edge = min(j*l-(n-1),n-j*h)
                best = edge if best is None else min(best,edge)
            check(best == min(ll.denominator*l-ll.numerator,rr.numerator-rr.denominator*h))
    for q in range(2,17):
        r = q-1
        s = Q(3,7)
        qbase = q+r*s
        for delta in (-Q(1,1000),Q(1,1000)):
            dy = delta/(qbase*(qbase+r*delta))
            check(delta == dy*qbase*qbase/(1-dy*qbase*r))
        for v in (-Q(2,7),Q(2,7)):
            for eps in (-Q(1,100),Q(1,100)):
                rhs = (1+eps)*v
                actual = rhs/(1+eps)
                lb = rhs/(1+Q(1,100)) if rhs>0 else rhs/(1-Q(1,100))
                ub = rhs/(1-Q(1,100)) if rhs>0 else rhs/(1+Q(1,100))
                check(lb <= actual <= ub)
    result = {'scope':'conditional written mathematics; no Lean/kernel verification',
        'inputs':{str(p.relative_to(ROOT)):sha(p) for p in (ip,pp,sp)},
        'literal_parent_terms':b+d-2,'bits':ctx.prec,'anchor':pair(anchor),
        'offset_bits':bits,'offset_numerators':[str(dlo),str(dhi)],
        'corridor':[pair(lo),pair(hi)],'width':aq(hi-lo).str(70),
        'offset':(aq(lo+hi-2*anchor)/2).str(90),
        'width_ratio_r512_independent':aq((hi-lo)/(oldhi-oldlo)).str(60),
        'endpoint_F_signs':[-1,1],'endpoint_F_bounds':endpoint_bounds,
        'endpoint_sign_margin_lower':margins,'window_coordinates':windows,
        'source_analytic_radius_used':analytic.str(60),
        'source_serialization_radius':finite.rad().str(55),
        'transport_debit':transport.str(60),'green_uniform_debit':green.str(60),
        'uniform_derivative_minus_Y':derivative_minus_Y.str(60),
        'uniform_all_three_physical_terms':[v.str(55) for v in physical_parts],
        'left_wall':pair(left),'right_wall':pair(right),'mediant':pair(med),
        'sharp_min_denominator':str(Rden),'nu':pair(nu),'minimal_K':str(K),
        'dstar':pair(ds),'C':str(C),'R_over_C':aq(Q(Rden,C)).str(60),
        'loss_parts':[v.str(60) for v in parts],'loss':loss.str(70),'cap':cap,
        'log10_Astar':(Astar.log()/arb(10).log()).str(65),
        'cusp_log10_negative_log':(cusp.log()/arb(10).log()).str(65),
        'rotation_log10_negative_log':(rotation.log()/arb(10).log()).str(65),
        'new_mediant_F_bounds':[mlo.str(90),mhi.str(90)],
        'new_mediant_cubic_window':wm.str(60),
        'new_mediant_sign_resolved':False,
        'sb_jumps':jumps,'supporting_assertions':COUNT,
        'farey_algorithm_assertions':farey.COUNT,
        'finite_regression_assertions':COUNT-begin,
        'source_grid_repeated':False,'uniqueness_claimed':False,
        'seconds':time.perf_counter()-started}
    (HERE/'certificate.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('sb_jumps','corridor')}),flush=True)


if __name__ == '__main__':
    main()
