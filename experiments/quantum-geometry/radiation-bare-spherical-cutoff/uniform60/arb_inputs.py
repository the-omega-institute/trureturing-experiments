"""Arb enclosures for exact nodes, event and step coefficient balls."""
import json
import math
import multiprocessing
import struct
import sys
from pathlib import Path

from flint import arb as B, acb as C, ctx

from runpy import run_path

ctx.prec = 128
ORDER = 23
TOL = B('1e-28')
R = 64
PI = B.pi()

def approximate_charge(turn, params):
    target = 2*math.pi*(7+turn)
    lo, hi = 1., 2.
    for _ in range(52):
        p = (lo+hi)/2
        ell, nu, m, _ = params(p)
        lam = nu*((1+m)/2)**(-2*nu)
        phase = 2*(lam/ell - (4/9)*math.log(216))
        if phase > target:
            lo = p
        else:
            hi = p
    return (lo+hi)/2

def bound(x):
    return math.nextafter(float(x.abs_upper()), math.inf)

def pair(x):
    assert x.is_finite()
    center = float(x.mid())
    return center, bound(x-B(center))

def upper(x):
    assert x.is_finite() and x >= 0
    return bound(x)

def geometry_const(p):
    ell = p/64
    nu = 1-3*ell/2
    m = (1+3*nu*nu).sqrt()
    z1 = (m-1)/(m+1)
    lam = nu*(-2*nu*((m+1)/2).log()).exp()
    return ell, nu, m, z1, lam

def root(f, approx, initial_distance):
    lo, hi = B(approx)-initial_distance, B(approx)+initial_distance
    sign = f(hi)>0
    assert (f(hi)>0 if sign else f(hi)<0)
    assert (f(lo)<0 if sign else f(lo)>0)
    for i in range(80):
        mid = (lo+hi)/2
        y = f(mid)
        if y>0:
            if sign:
                hi = mid
            else:
                lo = mid
        elif y<0:
            if sign:
                lo = mid
            else:
                hi = mid
        else:
            break
        if hi-lo < B('1e-23'):
            break
    assert hi-lo < B('1e-18'), (i,lo,hi,y)
    return lo.union(hi)

def charge(turn, approx):
    def f(p):
        ell, _, _, _, lam = geometry_const(p)
        return 2*(lam/ell-B(4)/9*B(216).log())-2*PI*(7+turn)
    return root(f,approx,B('1e-10'))

def event(p, approx_v):
    ell, nu, m, z1, lam = geometry_const(p)
    ep, np = B(1)/64, -B(3)/128
    lp = (1/nu-2*((1+m)/2).log()-2*(m-1)/m)*np
    sc = (ell/(64*lam)).log()/ell
    scp = (1/p-lp)/ell-sc/p
    D = 3*nu**2*(2*sc/3).exp()
    Dp = 2*np/nu+2*scp/3
    mc = (1+D).sqrt()
    def logs(vlog, analytic):
        w = D*(2*vlog/3).exp()
        mx = (1+w).sqrt(analytic=analytic)
        L = ((1+mx)/2).log(analytic=analytic)
        Lp = w*Dp/(2*mx*(1+mx))
        Lc = ((1+mc)/2).log()
        Lcp = D*Dp/(2*mc*(1+mc))
        run = nu*(vlog+3*(Lc-L))
        runp = np*(vlog+3*(Lc-L))+3*nu*(Lcp-Lp)
        r2 = (2*run).exp()
        g = ((1-ell)*vlog-2*nu*L).exp()/mx/(1+r2).sqrt(analytic=analytic)
        gp = g*(-ep*vlog-2*np*L-2*nu*Lp-w*Dp/(2*mx*mx)-r2/(1+r2)*runp)
        return g,gp
    integral_cache = {}
    def integral(v,j):
        key=(str(v),j)
        if key not in integral_cache:
            lv=v.log()
            def f(t, analytic):
                vlog=lv-t
                return logs(vlog,analytic)[j]*vlog.exp()
            # For t>=64, v<=3, |g(v e^-t) v e^-t| <= 9 e^(-1.9t).
            # Its p derivative is bounded by this bound times 100(1+t).
            val=C.integral(f,0,64,rel_tol=TOL,abs_tol=TOL)
            assert val.imag.contains(0)
            integral_cache[key]=val.real+B('0','1e-47')
        return integral_cache[key]
    ref=integral(B(1),0)
    # Narrower exact-event residual follows from monotonicity. Integrate only
    # fixed limits, then enclose the p derivative at the enclosed endpoint.
    v = root(lambda x: integral(x,0)-B(3)/2*ref, approx_v, B('1e-6'))
    assert 1 < v < 3 and abs(v-v.mid()) < B('1e-18')
    lv=v.log()
    Gp=integral(v.mid(),1)+B(0,'1e-18')*logs(C(lv),False)[1].real.abs_upper()
    vp=(B(3)/2*integral(B(1),1)-Gp)/logs(C(lv),False)[0].real
    sa=sc+lv
    sap=scp+vp/v
    X=3*nu*nu*(2*sa/3).exp()
    ma=(1+X).sqrt()
    za=X/(ma+1)**2
    zap=za*(2*np/nu+2*sap/3)/ma
    z1p=2*z1*np/(nu*m)
    end=sa+3*((1-za)/(1-z1)).log()
    endp=sap+3*(-zap/(1-za)+z1p/(1-z1))
    return end,ell*lv,endp,ep*lv+ell*vp

def coefficients(p,t,d):
    ell, nu, m, z1,_=geometry_const(p)
    z=z1*(2*t/3).exp()
    a=z/(1-z)
    nup=-B(3)/128
    zp=2*nup/(nu*m)
    common=2*nup/nu+4*zp*(a-z1/(1-z1))
    base=nu**2*((1-z1)/(1-z))**4
    q=[base*(2*ell*t).exp()]
    b=[base*((2-ell)*t).exp()]
    qp=[q[0]*(common+t/32)]
    bp=[b[0]*(common-t/64)]
    series=[a]
    ap=[]
    for j in range(1,ORDER-1):
        convolution=series[j-1]+sum(series[k]*series[j-1-k] for k in range(j))
        ap.append(zp*convolution)
        series.append(2*d/(3*j)*convolution)
        def next_coeff(values, derivs, rate, rate_p):
            next_value=d/j*(rate*values[-1]+B(8)/3*sum(series[k]*values[j-1-k] for k in range(j)))
            next_deriv=d/j*(rate*derivs[-1]+rate_p*values[-1]+B(8)/3*sum(
                series[k]*derivs[j-1-k]+ap[k]*values[j-1-k] for k in range(j)))
            values.append(next_value)
            derivs.append(next_deriv)
        next_coeff(q,qp,2*ell,B(1)/32)
        next_coeff(b,bp,2-ell,-B(1)/64)
    return q,b,qp,bp

def endpoint(p,t,lb,ep,bp):
    ell,nu,m,z1,_=geometry_const(p)
    q,b,qp,_=coefficients(p,t,B(-1))
    z=z1*(2*t/3).exp()
    qtime=(2*ell+B(8)/3*z/(1-z))*q[0]
    base=[1/(PI*0+ell),1/p,q[0],qp[0]+ep*qtime,ep*b[0]]
    for h in range(1,65):
        zz=h*lb.exp()/64
        j0=C(zz).bessel_j(0).real
        y0=C(zz).bessel_y(0).real
        base.append((PI*zz)**2/2*(j0*j0+y0*y0)*bp)
    return base

def audit_endpoint(p, clock):
    t = clock + B(0, '1e-12')
    ell, nu, m, z1, lam = geometry_const(p)
    assert 1 < p < 2 and B('1.9') < 2-ell
    sc = (ell/(64*lam)).log()/ell
    lp = (1/nu-2*((1+m)/2).log()-2*(m-1)/m)*(-B(3)/128)
    scp = (1/p-lp)/ell-sc/p
    D = 3*nu**2*(2*sc/3).exp()
    assert D < B('1e-85') and abs(-3/(64*nu)+2*scp/3) < 1000
    q,b,qp,bp = coefficients(p,t,B(-1))
    frequency = 4096*max(q[0].abs_upper(), b[0].abs_upper())
    tangent = 4096*max(qp[0].abs_upper(), bp[0].abs_upper())/16
    assert frequency + tangent < 100
    z = z1*(2*t/3).exp()
    assert 0 < 2*ell+B(8)/3*z/(1-z) < 2
    assert q[0] > B('1e-8')


def generate(job):
    index, fixture, work, (numerator, denominator) = job
    source = run_path(str(fixture))
    turn = B(numerator)/denominator
    approx_p = approximate_charge(numerator/denominator, source["params"])
    p = charge(turn, approx_p)
    v = source["geometry"](approx_p, 96)[0]
    end,lb,ep,bp=event(p,v)
    tend=float(end.mid())
    end_remainder = upper((end-B(tend)).abs_upper())
    assert 0 < end_remainder < 4e-14
    # Persist the actual event in the endpoint coefficients. The tiny time
    # displacement of the oscillator state is bounded separately.
    audit_endpoint(p, end)
    end_values=endpoint(p,end,lb,ep,bp)
    ell,nu,m,z1,_=geometry_const(p)
    values=[nu,-B(3)/(128*nu),PI/(64**3),*end_values]
    assert len(values)==72
    rows=[]
    t=0.
    while t>tend:
        tb=B(t)
        z=z1*(2*tb/3).exp()
        q0=nu**2*((1-z1)/(1-z))**4*(2*ell*tb).exp()
        b0=q0*((2-3*ell)*tb).exp()
        maxomega=64*q0.sqrt()
        d=-.5
        while B(-d)*maxomega > B('0.60'):
            d/=2
        if t+d<tend:
            d=tend-t
        tnext=t+d
        assert B(t)+B(d)==B(tnext)
        db=B(d)
        radius=max(-6*db,B('0.001'))
        Z=z*(2*radius/3).exp()
        assert Z < 1
        f=((1-z)/(1-Z))**4
        q_disk=q0*f*(2*ell*radius).exp()
        b_disk=b0*f*((2-ell)*radius).exp()
        P=3/(64*nu)+4*abs(-B(3)/(64*nu*m))*(z1/(1-z1)+Z/(1-Z))+(abs(tb)+radius)/32
        ratio0=q_disk/q0
        ratio1=(q_disk+4095*b_disk)/(q0+4095*b0)
        ratio=max(ratio0.upper(),ratio1.upper())
        K=max(B(1), (ratio*(1+P/16)).upper())*maxomega
        rr=-db/radius
        tail=(radius*K).exp()*rr**ORDER/(1-rr)
        coupling=-db*P*maxomega/16
        rows.append(struct.pack('=3d',d,upper(tail),upper(coupling)))
        qs=coefficients(p,tb,db)
        assert len(qs[0])==ORDER-1
        fs=[item for j in range(ORDER-1) for v in qs for item in pair(v[j]*db**2*(B(1)/16 if v is qs[2] or v is qs[3] else 1))]
        rows.append(struct.pack(f'={len(fs)}d',*fs))
        # An independent copy of unscaled q and b for the energy norm.
        rows.append(struct.pack('=4d',*pair(q0),*pair(b0)))
        t=tnext
    header=[item for x in values for item in pair(x)]
    out=struct.pack('=id',len(rows)//3,end_remainder)+struct.pack(f'={len(header)}d',*header)+b''.join(rows)
    (work / f'uniform60-cert-{index:02}.bin').write_bytes(out)
    return [index, pair(p), pair(end), len(rows)//3]

def target():
    a=B(4)/9
    s=C(1,-a).gamma()**2*(C(0,2*a)*(a/2).log()).exp()/(2*PI*a)
    v=-4*PI*a*s.conjugate()/C(1,-a)
    return [pair(v.real),pair(v.imag)]

if __name__ == "__main__":
    fixture, work = map(Path, sys.argv[1:3])
    decay = B('1.9')
    assert 900*(-decay*64).exp()*(65/decay+1/decay**2) < B('1e-47')
    with multiprocessing.Pool(int(sys.argv[3])) as pool:
        jobs = [(index, fixture, work, (index, 60)) for index in range(60)]
        nodes = pool.map(generate, jobs)
    (work / "arb-inputs.json").write_text(json.dumps({"nodes": nodes, "target": target()}) + "\n")
