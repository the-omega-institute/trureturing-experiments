"""Independent complete-source transport and exact Farey enclosure.

Retains the original source, physical Green and all-return suppliers as
conditions. Directed arithmetic here is not Lean/kernel verification.
"""
import hashlib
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


def integer(value):
    found = value.unique_fmpz()
    check(found is not None)
    return int(found)


def pair(value):
    return [str(value.numerator), str(value.denominator)]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def narrowest_farey(lo, hi):
    """Stern--Brocot bracketing with binary-searched maximal jumps."""
    check(0 < lo <= hi < 1)
    a, c, p, q = 0, 1, 1, 1
    jumps = []
    while True:
        med = Q(a+p, c+q)
        if lo <= med <= hi:
            check(p*c-a*q == 1)
            return Q(a,c), Q(p,q), med, jumps
        below = med < lo

        def passed(k):
            return (Q(a+k*p,c+k*q) < lo if below
                    else hi < Q(p+k*a,q+k*c))

        lower, upper = 1, 2
        while passed(upper):
            lower, upper = upper, 2*upper
        while upper-lower > 1:
            mid = (lower+upper)//2
            if passed(mid):
                lower = mid
            else:
                upper = mid
        if below:
            a, c = a+lower*p, c+lower*q
        else:
            p, q = p+lower*a, q+lower*c
        jumps.append(["left" if below else "right", str(lower)])
        check(p*c-a*q == 1)
        check(Q(a,c) < lo <= hi < Q(p,q))


def main():
    started = time.perf_counter()
    ctx.prec = 40000
    ip = ROOT/'r509/review/input.json'
    pp = ROOT/'r509/review/parent.json'
    sp = ROOT/'r509/review/source320.json'
    inp, prior, src = (json.loads(v.read_text()) for v in (ip,pp,sp))
    check(prior['input_sha256'] == sha(ip))
    b,d = 1000,2001
    check((inp['b'],inp['d'],inp['sigma']) == (b,d,1))
    anchor = Q(int(inp['s_num']),int(inp['s_den']))
    qc,rc,P,Pm,mint = [int(inp[k]) for k in
        ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer')]
    check(Pm*qc-P*rc == 1 and 0 <= rc < qc)
    q0 = qc+rc*anchor

    def chart(u):
        return mint+(P+Pm*u)/(qc+rc*u)

    y0q = chart(anchor)
    check(y0q == Q(int(inp['y_num']),int(inp['y_den'])))
    check(y0q.denominator == qc*anchor.denominator+rc*anchor.numerator)
    check(Q(int(inp['a_num']),int(inp['a_den'])) ==
          -2*(1/(y0q+Q(2,d))+1/(y0q+Q(1,b))))

    pi = arb.pi()
    def literal_cotangent(a,q):
        return sum((arb((a*j)%q)/q*(pi*j/q).cot()
                    for j in range(1,q)), arb(0))
    Vdb,Vbd = literal_cotangent(d,b),literal_cotangent(b,d)
    kappa = (2*pi).log()-arb.const_euler()
    p = arb(d)/b
    T = ((1-p)*p.log()/2+(p+1)*kappa/2-pi*(Vdb+Vbd)/(2*b))/p.sqrt()
    lam = -1+(1-b)*kappa/2+(b+d)*p.log()/2-pi*(Vdb-Vbd)/2
    Y = lam.exp()
    alpha = arb(1)/b+arb(3)/(2*d)-T/(4*arb(b*d).sqrt())
    check(0 < T < 2 and Y > arb(5000).exp())
    check(abs(Y*(aq(y0q)-(Y-alpha))) < 1)
    # Exact floor enclosure retains its independent original arithmetic
    # radius. Source serialization and all four analytic terms are retained.
    scale = arb(10)**prior['smooth_floor_places']
    k = int(prior['smooth_floor'])
    C0 = arb(2*k+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    finite, analytic = arb(src['finite_approx']),arb(src['analytic_radius'])
    check(finite.rad() > arb(src['arithmetic_radius']))
    check(len(src['debits']) == 4)
    check(sum((arb(v) for v in src['debits'].values()),arb(0)).overlaps(analytic))
    jlo,jhi = finite.lower()-analytic.upper(),finite.upper()+analytic.upper()
    transport = 2/Y*(3+(Y/2).log())
    green = 4/Y**2
    rhslo = jlo-C0.upper()-(transport+green).upper()
    rhshi = jhi-C0.lower()+(transport+green).upper()
    check(rhslo > 0 and rhshi > rhslo)
    # Csm' lies in Y+[-12,12], so inverse MVT is applied to separate
    # directed endpoints. The result uses no derivative of Phi or J.
    vlo = rhslo/(1+12/Y)
    vhi = rhshi/(1-12/Y)
    check(vlo > 0 and Y-vhi*rc*aq(q0) > 0)
    ulo = vlo*aq(q0*q0)/(Y-vlo*rc*aq(q0))
    uhi = vhi*aq(q0*q0)/(Y-vhi*rc*aq(q0))
    bits = 384
    dlo = integer((ulo.lower()*2**bits).floor())-1
    dhi = integer((uhi.upper()*2**bits).ceil())+1
    lo,hi = anchor+Q(dlo,2**bits),anchor+Q(dhi,2**bits)
    check(aq(lo-anchor) < ulo and uhi < aq(hi-anchor))
    check(0 < anchor < lo < hi < 1)
    old = json.loads((ROOT/'r504/farey_strip.json').read_text())
    oldlo,oldhi = (Q(int(n),int(d)) for n,d in old['corridor'])
    check(oldlo < lo < hi < oldhi)

    def smooth(yy):
        vv = 1/yy
        cc,dd = b+vv,d+2*vv
        B = b*d/(cc*dd)
        z = vv/(d*cc)
        R = 1+(z-arb(b)/d)*(arb(1)/2+z/3+z*z/4)-T*(arb(b)/d).sqrt()/(1+(1-z).sqrt())**2
        A2 = (2*vv/d).log1p()+vv*R/cc
        return (yy.log()-lam+A2)/(B*vv*vv)

    check(arb(k)/scale < smooth(aq(y0q)) < arb(k+1)/scale)
    margins, windows = [],[]
    for i,u in enumerate((lo,hi)):
        yy = aq(chart(u))
        window = Y*(yy-(Y-alpha))
        check(abs(window) < 1)
        windows.append(window.str(90))
        value = (smooth(yy).upper()-jlo+(transport+green).upper() if i==0
                 else smooth(yy).lower()-jhi-(transport+green).upper())
        check(value < 0 if i==0 else value > 0)
        margins.append((-value.upper() if i==0 else value.lower()).str(40))
        exactdy = chart(u)-y0q
        check(exactdy == (u-anchor)/((qc+rc*u)*q0))
        ee = exactdy*q0*q0
        check(u-anchor == ee/(1-ee*rc/q0))

    left,right,med,jumps = narrowest_farey(lo,hi)
    check(left < lo < med < hi < right)
    check(right.numerator*left.denominator-left.numerator*right.denominator==1)
    Rden = med.denominator
    check(Rden == left.denominator+right.denominator)
    nu = min(left.denominator*lo-left.numerator,
             right.numerator-right.denominator*hi)
    check(0 < nu < Q(1,2))
    invnu = 1/nu
    Kmin = max(Rden,invnu.numerator//invnu.denominator)
    check(Q(1,Kmin+1) < nu)
    check(Kmin == Rden or Q(1,Kmin) >= nu)
    aa,bb = right-lo,right-hi
    ds = right.denominator*aa
    ccost = (1/ds).numerator//(1/ds).denominator
    qr = arb(right.denominator)
    parts = [2*(1+(qr/2).log()),(2*qr.log()+1)/qr,
             abs((1+aq(bb).log())/qr),aq(aa),
             (4+arb(97)/32*aq(aa))*(pi*pi/24)*qr**3*aq(aa)**2]
    loss = sum(parts,arb(0))
    cap = integer(loss.ceil())
    check(cap-1 < loss < cap)
    Astar = arb(3)*Y*qc/4
    cusp_logscale = ((Astar-cap)/aq(ds)).log()/arb(10).log()
    rotation_logscale = (Rden*Astar).log()/arb(10).log()

    # Exact finite regressions test the sharp denominator and distance
    # statement on a collection unrelated to the huge original chart.
    regression_start = COUNT
    for den in range(3,18):
        for num in range(1,den):
            xx=Q(num,den)
            radius=Q(1,1000)
            l,h=max(Q(1,10000),xx-radius),min(Q(9999,10000),xx+radius)
            ll,rr,mm,_=narrowest_farey(l,h)
            best=None
            for j in range(1,min(80,mm.denominator)):
                low=(l*j).numerator//(l*j).denominator+1
                check(low > h*j)
                edge=min(j*l-(low-1),low-j*h)
                best=edge if best is None else min(best,edge)
            if mm.denominator < 80:
                check(best == min(ll.denominator*l-ll.numerator,
                                  rr.numerator-rr.denominator*h))
    result = {
        'scope':'conditional written mathematics; no Lean/kernel verification',
        'inputs':{str(v.relative_to(ROOT)):sha(v) for v in (ip,pp,sp)},
        'literal_parent_terms':b+d-2,'bits':ctx.prec,'anchor':pair(anchor),
        'offset_bits':bits,'offset_numerators':[str(dlo),str(dhi)],
        'corridor':[pair(lo),pair(hi)],'width':aq(hi-lo).str(65),
        'offset':(aq(lo+hi-2*anchor)/2).str(80),
        'width_ratio_previous':aq((hi-lo)/(oldhi-oldlo)).str(50),
        'endpoint_F_signs':[-1,1],'endpoint_sign_margin_lower':margins,
        'window_coordinates':windows,
        'source_analytic_radius':src['analytic_radius'],
        'source_serialization_radius':finite.rad().str(50),
        'transport_debit':transport.str(50),'green_uniform_debit':green.str(50),
        'left_wall':pair(left),'right_wall':pair(right),'mediant':pair(med),
        'sharp_min_denominator':str(Rden),'nu':pair(nu),'minimal_K':str(Kmin),
        'dstar':pair(ds),'C':str(ccost),'R_over_C':aq(Q(Rden,ccost)).str(60),
        'loss_parts':[v.str(55) for v in parts],'loss':loss.str(65),'cap':cap,
        'log10_Astar':(Astar.log()/arb(10).log()).str(55),
        'cusp_log10_negative_log_scale':cusp_logscale.str(55),
        'rotation_log10_negative_log_scale':rotation_logscale.str(55),
        'sb_jumps':jumps,'supporting_assertions':COUNT,
        'finite_regression_assertions':COUNT-regression_start,
        'source_grid_repeated':False,'uniqueness_claimed':False,
        'seconds':time.perf_counter()-started}
    (HERE/'certificate.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result),flush=True)


if __name__ == '__main__':
    main()
