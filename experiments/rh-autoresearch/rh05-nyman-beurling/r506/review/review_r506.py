#!/opt/homebrew/opt/python@3.12/libexec/bin/python3
"""Independent RH05 R506 exact review; handwritten mathematics is uncompiled.

Run with PYTHONDONTWRITEBYTECODE=1 and Python 3.12.  No producer files are read.

CONDITIONS: b is real >=1000, sigma in {-1,1}, d=2b+sigma, y>=1.
The supplied actual-graph identity is an assumption, not proved here.

Let F(v,s)=partial_s W(1/v,1/s), v=1/y.  Since M_s=-H and
a(y)=-W(y,y), integration by parts gives the ENTIRE-tail identity
  R(y) = -integral_y^infinity W_t(y,t) P(t) dt
       = integral_0^v F(v,s) P(1/s) ds.
P is bounded, W=O(t^-3), and W_t=O(t^-4), so the boundary at infinity
vanishes.  No derivative of Phi is used.

Write
  V(s)=2*d^2*s^3/(d+2s)^3,
  U(s)=2*s^3*(b^2*d^2-6*b*d*s^2-2*(d+2*b)*s^3)
        /((d+2s)^3*(b+s)^3),
  A(y)=(d*y+2)*(b*y+1)^2, C(y)=y*(d*y+2)*(b*y+1).
Then W=C*V-A*U, F=C*V'-A*U'.  For y2>=y1, v_i=1/y_i,
  e2-e1 = integral_0^v2 [(C2-C1)V'-(A2-A1)U'] P(1/s) ds
          - integral_v2^v1 [C1 V'-A1 U'] P(1/s) ds + S2-S1.
This is a common-tail pairing, with the full common tail retained.
For delta=y2-y1, use C2-C1=delta*c12, A2-A1=delta*a12, where
  c12=d*b*(y1^2+y1*y2+y2^2)+(d+2*b)*(y1+y2)+2,
  a12=d*b^2*(y1^2+y1*y2+y2^2)+(2*d*b+2*b^2)*(y1+y2)+d+4*b.
These formulas extend continuously to delta=0; no 1/b-2/d division.

UNIFORM KERNEL CERTIFICATE: put r=s/v, x=v/b, h=2*v/d.  W=v*f,
  f=2*r^4*(1+h)*(1+x)^2*(2+(h+x)r)/((1+hr)^2*(1+xr)^3)
    -2*r^3*(1-r)*(1+h)*(1+x)/((1+hr)^3*(1+xr)).
Here 0<=r<=1, 0<=x,h<=1/999.  Define f0=6r^4-2r^3 and
g=(-r*d_r+x*d_x+h*d_h)f_r.  Exact coefficient majorants below prove
  |f_r-f0'| <= r^2/4, |g-(12r^2-72r^3)| <= 3r^2/5.
They use a positive denominator >=1 and sum the absolute numerator
coefficients with x,h<=1/999; r^2 is factored out.  Thus
  integral_0^1 |f_r| <= 257/64+1/12 = 787/192,
  |f_r(1)|+integral_0^1 |g| <= 18+1/4+14+1/108+1/5.
Differentiation under this absolutely convergent P-integral yields
  R_y=-v^2*(F(v,v)P(y)+integral_0^v F_v(v,s)P(1/s) ds).
Consequently |R|<=787/(6144*y), |R_y|<=2191/(2160*y^2).
The expression involving P(1/s) at s=0 means an improper integral;
P(1/s) need not have a limit there.  The kernels vanish sufficiently fast.

FULL S SERIES: T(z)=L2-1/2-z/3-z^2/4=z^3*L5(z),
L5(z)=integral_0^1 t^4/(1-z*t) dt >0 for real |z|<1.
With rho=|z|, C0=b/d, Y=(y+2/d)/b,
  T0=rho^3/(5*(1-rho)), T1=rho^2*(3-2*rho)/(5*(1-rho)^2),
  |S|<=Y*(C0+rho)*T0,
  |S_y|<=(C0+rho)*T0/b
           +Y*rho/(y+1/b)*(T0+(C0+rho)*T1).
The exact global majorants below give |S|<=10^-22/y^2 and
|S_y|<=10^-22/y^3.  S has sign -sigma, without truncating its tail.
Therefore use E(y)=787/(6144*y)+10^-22/y^2 and
L(y)=2191/(2160*y^2)+10^-22/y^3.  e is C^1 and
|e(y2)-e(y1)|<=integral_y1^y2 L(y)dy <= L(y1)*(y2-y1).

ORIGINAL WEIGHTED CHART: on a finite [u1,u2], u2>u1, suppose q,r0
are real, q+r0*u never vanishes, y(u)>=1, y'=1/(q+r0*u)^2.
Let B be measurable with 0<=B<=97/32 a.e.,
m(u)=exp(-integral_u1^u B), mu=m(u2), J=integral_u1^u2 m>0.
The exact AC identity is
  mu*e(y2)-e(y1)=integral_u1^u2 m*(e_y*y'-B*e) du.
Thus the normalized absolute error is at most
  integral m*[L(y)/(q+r0*u)^2+B*E(y)]/J
  <= sup_[u1,u2] [L(y)/(q+r0*u)^2+(97/32)*E(y)].
It remains bounded as u2-u1 ->0 at any fixed nonpole point.  B need
not have a pointwise limit; no assertion of a limit is made without one.
An endpoint-only bound using the SAME decreasing E,L is
  |mu*e(y2)-e(y1)|/J
    <= [mu*L(y1)*(y2-y1)+(1-mu)*E(y1)]/J
    <= L(y1)/((q+r0*u1)*(q+r0*u2))+(97/32)*E(y1).
Indeed y2-y1=(u2-u1)/((q+r0*u1)*(q+r0*u2)), J>=mu*(u2-u1),
and 1-mu=integral B*m <= (97/32)*J.  The endpoint product is positive
because the chart has no pole on the interval.  This includes r0=0.
For an unnormalized weight divide both numerator and denominator by
m(u1), equivalently use integral m/m(u1) in the stated denominator.

PRIMITIVE: B3(X)=X^3-3X^2/2+X/2 and B2(X)=X^2-X+1/6.
B3'/3=B2; B3(0)=B3(1), B3'(0)=B3'(1), so the periodically
extended terms are C^1.  |B2|<=1/6, |B3|<1/20 on [0,1].
The M-test for both series proves P'=Phi for the COMPLETE series.
For N>=1 the full tails satisfy |P-P_N|<=1/(120N^2),
|Phi-Phi_N|<=1/(6N).  Also zeta(3)<=1+1/8+integral_2^infinity
t^-3 dt=5/4, hence |P|<=1/48<1/32.  We retain the supplied 1/32
in E,L.  Exact polynomial identities, Sturm counts, and rational
enclosures support this argument; this is not a Lean/formal proof.

GAP: these estimates alone do not give actual-root uniqueness.  A
strict signed margin for the full principal/corrected root residual
(including the retained aP term where relevant), exceeding this
weighted error budget throughout the candidate interval, is still
required.  The actual-graph identity was supplied, not independently
derived from a root equation in this review.
"""

import json
import sys
from fractions import Fraction as Q
from pathlib import Path

import sympy as sp


HERE = Path(__file__).resolve().parent
assert Path.cwd().resolve() == HERE, "Run only inside the review directory"
assert sys.version_info[:2] == (3, 12)
checks = {}


def record(name, count):
    checks[name] = count


def symbolic_checks():
    s, b, d, v = sp.symbols("s b d v", positive=True)
    c, cv, qs, qv = b+s, b+v, d+2*s, d+2*v
    D = 1/c-1/cv
    w = 1/(qs*c**2)
    M = w+2*D/qs**2
    H = 4/(qs**2*c**2)+2/(qs*c**3)+8*D/qs**3
    assert sp.factor(sp.together(sp.diff(M,s)+H)) == 0
    N0 = 2*s**4*(2*b*d+(d+2*b)*s)/(qs**2*c**3)
    G = -2*d**2*s**3/qs**3
    rawN = 4*s**4*M-2*s**3*D/qs-s**5*H
    assert sp.factor(sp.together(rawN-N0-D*G)) == 0
    V = -G
    U = 2*s**3*(b*b*d*d-6*b*d*s*s-2*(d+2*b)*s**3)/(qs**3*c**3)
    assert sp.factor(sp.together(N0+G/c+U)) == 0
    A = qv*cv**2/v**3
    C = A/cv
    W = A*rawN
    assert sp.factor(sp.together(W-(C*V-A*U))) == 0
    a = -2*v*(d/qv+b/cv)
    assert sp.factor(sp.together(W.subs(s,v)+a)) == 0
    rr,x,h = sp.symbols("r x h", positive=True)
    scaled = (C*V-A*U).subs({s:rr*v,b:v/x,d:2*v/h}, simultaneous=True)/v
    f = (2*rr**4*(1+h)*(1+x)**2*(2+(h+x)*rr)/((1+h*rr)**2*(1+x*rr)**3)
         -2*rr**3*(1-rr)*(1+h)*(1+x)/((1+h*rr)**3*(1+x*rr)))
    assert sp.factor(sp.together(scaled-f)) == 0
    yy1, yy2 = sp.symbols("y1 y2")
    a12 = d*b*b*(yy1**2+yy1*yy2+yy2**2)+(2*d*b+2*b*b)*(yy1+yy2)+d+4*b
    c12 = d*b*(yy1**2+yy1*yy2+yy2**2)+(d+2*b)*(yy1+yy2)+2
    Ay = lambda yy: (d*yy+2)*(b*yy+1)**2
    Cy = lambda yy: yy*(d*yy+2)*(b*yy+1)
    assert sp.expand(Ay(yy2)-Ay(yy1)-(yy2-yy1)*a12) == 0
    assert sp.expand(Cy(yy2)-Cy(yy1)-(yy2-yy1)*c12) == 0
    record("symbolic_kernel_and_divided_difference_identities", 8)
    return s,b,d,v,U,V


def uniform_kernel_certificate():
    rr,x,h = sp.symbols("r x h")
    H,X = 1+h*rr,1+x*rr
    N = sp.expand(2*rr**4*(1+h)*(1+x)**2*H*(2+(h+x)*rr)
                  -2*rr**3*(1-rr)*(1+h)*(1+x)*X**2)
    N1 = sp.expand(sp.diff(N,rr)*H*X-3*N*(h*X+x*H))
    den = H**4*X**4
    # Euler operator annihilates H and X, avoiding a costly rational gcd.
    Ng = sp.expand(-rr*sp.diff(N1,rr)+x*sp.diff(N1,x)+h*sp.diff(N1,h))
    eps = sp.Rational(1,999)
    bounds = {}
    for name,poly,limit in [
        ("f_r",sp.expand(N1-(24*rr**3-6*rr**2)*den),sp.Rational(1,4)),
        ("g",sp.expand(Ng-(12*rr**2-72*rr**3)*den),sp.Rational(3,5)),
    ]:
        terms = sp.Poly(poly,rr,x,h).terms()
        assert all(k[0]>=2 and k[1]+k[2]>=1 for k,c in terms)
        bound = sum(abs(c)*eps**(k[1]+k[2]) for k,c in terms)
        assert bound < limit
        bounds[name] = {"coefficient_majorant": str(bound),
                        "majorant_decimal": float(bound),
                        "certified_bound_times_r_squared": str(limit),
                        "numerator_terms": len(terms)}
    f0 = 6*rr**4-2*rr**3
    g0 = 12*rr**2-72*rr**3
    variation = -sp.integrate(sp.diff(f0,rr),(rr,0,sp.Rational(1,4)))+sp.integrate(sp.diff(f0,rr),(rr,sp.Rational(1,4),1))
    gnorm = sp.integrate(g0,(rr,0,sp.Rational(1,6)))-sp.integrate(g0,(rr,sp.Rational(1,6),1))
    assert variation == sp.Rational(257,64)
    assert gnorm == 14+sp.Rational(1,108)
    assert (variation+sp.Rational(1,12))/32 == sp.Rational(787,6144)
    assert (18+sp.Rational(1,4)+gnorm+sp.Rational(1,5))/32 == sp.Rational(2191,2160)
    record("uniform_exact_polynomial_majorants",2)
    return bounds


def rq(expr,sub):
    out=expr.subs(sub)
    assert out.is_Rational
    return Q(int(sp.numer(out)),int(sp.denom(out)))


def exact_kernel_samples(symbolic):
    s,b,d,v,U,V = symbolic
    Up,Vp=sp.diff(U,s),sp.diff(V,s)
    sample_count=0
    endpoint_count=0
    close_count=0
    for bv in (1000,1001,123456):
        for sig in (-1,1):
            dv=2*bv+sig
            for yv in (Q(1),Q(7,3),Q(1000001,1000)):
                vv=1/yv
                for r in (Q(0),Q(1,4),Q(1,3),Q(1,2),Q(1)):
                    ss=vv*r
                    cs,cv,qs,qv=bv+ss,bv+vv,dv+2*ss,dv+2*vv
                    DD=1/cs-1/cv
                    ww=1/(qs*cs**2)
                    MM=ww+2*DD/qs**2
                    HH=4/(qs**2*cs**2)+2/(qs*cs**3)+8*DD/qs**3
                    W=(4*ss**4*MM-2*ss**3*DD/qs-ss**5*HH)*qv*cv**2/vv**3
                    aa=(dv*yv+2)*(bv*yv+1)**2
                    cc=yv*(dv*yv+2)*(bv*yv+1)
                    uu=rq(U,{s:sp.Rational(ss.numerator,ss.denominator),b:bv,d:dv})
                    vvker=rq(V,{s:sp.Rational(ss.numerator,ss.denominator),b:bv,d:dv})
                    assert W==cc*vvker-aa*uu
                    if r==1:
                        av=-2*(1/(yv+Q(2,dv))+1/(yv+Q(1,bv)))
                        assert W==-av
                        endpoint_count+=1
                    sample_count+=1
            # Exact nonzero endpoint separation, far below binary64 precision.
            y1=Q(7,3)
            for digits in (12,40,100):
                delta=Q(1,10**digits); y2=y1+delta
                for ss in (Q(0),1/y2,Q(1,2)/y2):
                    sub={s:sp.Rational(ss.numerator,ss.denominator),b:bv,d:dv}
                    up,vp=rq(Up,sub),rq(Vp,sub)
                    A=lambda yy:(dv*yy+2)*(bv*yy+1)**2
                    C=lambda yy:yy*(dv*yy+2)*(bv*yy+1)
                    qa=dv*bv*bv*(y1*y1+y1*y2+y2*y2)+(2*dv*bv+2*bv*bv)*(y1+y2)+dv+4*bv
                    qc=dv*bv*(y1*y1+y1*y2+y2*y2)+(dv+2*bv)*(y1+y2)+2
                    F1=C(y1)*vp-A(y1)*up
                    F2=C(y2)*vp-A(y2)*up
                    assert A(y2)-A(y1)==delta*qa
                    assert C(y2)-C(y1)==delta*qc
                    assert F2-F1==delta*(qc*vp-qa*up)
                    close_count+=1
    record("exact_original_sign_kernel_samples",sample_count)
    record("exact_y_equals_t_endpoint_cancellations",endpoint_count)
    record("exact_close_endpoint_common_tail_kernel_checks",close_count)


def series_S_checks():
    b0,d0=Q(1000),Q(1999)
    rho0=1/(b0*d0)
    alpha=1+2/d0; beta=1+1/b0**2
    cS=alpha*beta/(5*d0**4*b0**3*(1-rho0))
    cSp=beta/(5*d0**4*b0**3*(1-rho0))+alpha/(5*d0**4*b0**5*(1-rho0))+3*alpha*beta/(5*d0**4*b0**3*(1-rho0)**2)
    assert cS<Q(1,10**22) and cSp<Q(1,10**22)
    count=0
    for bv in (1000,123456):
        for sig in (-1,1):
            dv=2*bv+sig
            for yy in (Q(1),Q(7,3),Q(7,3)+Q(1,10**100),Q(10**10)):
                z=Q(sig,1)/(dv*(bv*yy+1)); rho=abs(z)
                # Enclose the COMPLETE L5 series, not just a finite head.
                N=12
                head=sum((z**k/Q(k+5) for k in range(N+1)),Q(0))
                tail=rho**(N+1)/(Q(N+6)*(1-rho))
                assert head-tail>0
                pref=(yy+Q(2,dv))/bv*(z-Q(bv,dv))*z**3
                lo,hi=sorted((pref*(head-tail),pref*(head+tail)))
                assert (hi<0 if sig==1 else lo>0)
                bound=(yy+Q(2,dv))/bv*(Q(bv,dv)+rho)*rho**3/(5*(1-rho))
                assert max(abs(lo),abs(hi))<=bound
                assert bound<=Q(1,10**22)/yy**2
                count+=1
    record("S_full_series_rational_enclosures_original_signs",count)
    return {"global_S_coefficient_upper":str(cS),
            "global_S_derivative_coefficient_upper":str(cSp),
            "both_less_than":"1/10000000000000000000000"}


def bernoulli_full_series_certificate():
    X=sp.symbols("X")
    B2=X**2-X+sp.Rational(1,6)
    B3=X**3-sp.Rational(3,2)*X**2+X/2
    assert sp.diff(B3,X)/3==B2
    assert B3.subs(X,0)==B3.subs(X,1)==0
    assert sp.diff(B3,X).subs(X,0)==sp.diff(B3,X).subs(X,1)
    assert sp.expand(B2+sp.Rational(1,12)-(X-sp.Rational(1,2))**2)==0
    assert sp.expand(sp.Rational(1,6)-B2-X*(1-X))==0
    for sign in (-1,1):
        poly=sp.Poly(sp.Rational(1,20)+sign*B3,X)
        assert poly.count_roots(0,1)==0
        assert poly.eval(0)>0 and poly.eval(1)>0
    assert (1+Q(1,8)+Q(1,8))/60 == Q(1,48)<Q(1,32)
    N=128
    enclosures=[]
    for xx in (Q(1,7),Q(5,13),Q(1,7)+Q(1,10**100),Q(1,2)):
        phead=Q(0); phihead=Q(0)
        for n in range(1,N+1):
            nx=n*xx; frac=nx-nx.numerator//nx.denominator
            phead+=(frac**3-Q(3,2)*frac**2+frac/2)/(3*n**3)
            phihead+=(frac**2-frac+Q(1,6))/n**2
        ptail=Q(1,120*N*N); phitail=Q(1,6*N)
        assert abs(phead)+ptail<Q(1,32)
        if xx==Q(1,2):
            assert phead==0  # Every term vanishes, hence full P(1/2)=0.
        enclosures.append({"x":str(xx),"P_interval":[str(phead-ptail),str(phead+ptail)],
                           "Phi_interval":[str(phihead-phitail),str(phihead+phitail)]})
    record("bernoulli_symbolic_and_exact_Sturm_checks",8)
    record("complete_series_value_enclosures",len(enclosures))
    # Compact JSON: decimals are only display; these rational radii are certificates.
    return {"N":N,"P_tail_radius":str(ptail),"Phi_tail_radius":str(phitail),
            "P_interval_displays":[[float(Q(e["P_interval"][0])),float(Q(e["P_interval"][1]))] for e in enclosures],
            "display_only":True,"uniform_full_P_bound":"1/48",
            "exact_intervals_reproducible_by_program":True}


def weighted_identity_support():
    # Rational exact nonconstant weight, chart, and error.  This checks the
    # product/chain identity and its normalized bound without any cancellation
    # in a tiny interval.  m=1/(1+k*u), B=k/(1+k*u), y=1+u/(1+u).
    u,k=sp.symbols("u k",positive=True)
    yy=1+u/(1+u); m=1/(1+k*u); B=k/(1+k*u)
    ee=1/(1+yy)
    assert sp.factor(sp.diff(yy,u)-(1+u)**-2)==0
    assert sp.factor(sp.diff(m,u)+B*m)==0
    e_y=-1/(1+yy)**2
    assert sp.factor(sp.diff(m*ee,u)-m*(e_y/(1+u)**2-B*ee))==0
    u1,u2,q,r0=sp.symbols("u1 u2 q r0")
    chart_increment=(u2-u1)/((q+r0*u1)*(q+r0*u2))
    assert sp.factor(sp.diff(chart_increment,u2)-(q+r0*u2)**-2)==0
    assert chart_increment.subs(u2,u1)==0
    count=0
    for digits in (1,12,40,100):
        delta=Q(1,10**digits); kv=Q(97,32)
        y1=Q(1); y2=1+delta/(1+delta)
        mu=1/(1+kv*delta)
        e1=1/(1+y1); e2=1/(1+y2)
        # J >= delta*mu.  E<=1/2, slope<=1/4, y'<=1.
        assert y2-y1==delta/(1+delta)
        assert abs(mu*e2-e1)/(delta*mu)<=Q(1,4)/(1+delta)+Q(97,64)
        count+=1
    record("weighted_chart_symbolic_product_chain_identities",5)
    record("weighted_exact_close_endpoint_checks",count)


def main():
    symbolic=symbolic_checks()
    kernel=uniform_kernel_certificate()
    exact_kernel_samples(symbolic)
    s_bounds=series_S_checks()
    primitive=bernoulli_full_series_certificate()
    weighted_identity_support()
    result={
        "review":"RH05 Round506 independent executable mathematics",
        "status":"all_exact_checks_passed",
        "conditions":["b>=1000 real; sigma=+/-1; d=2b+sigma; y>=1",
                      "supplied actual-graph identity assumed",
                      "weighted chart: u2>u1 finite; q+r*u nonzero throughout; y>=1",
                      "B measurable, 0<=B<=97/32 a.e.; weight normalized by m(u1)"],
        "E(y)":"787/(6144*y)+1/(10^22*y^2)",
        "L(y)":"2191/(2160*y^2)+1/(10^22*y^3)",
        "common_tail":"Full exact paired increment and polynomial divided differences in program docstring",
        "weighted_bound":"integral m*(L(y)/(q+r*u)^2+B*E(y))/integral m <= sup(L(y)/(q+r*u)^2+(97/32)*E(y))",
        "weighted_endpoint_bound":"L(y1)/((q+r*u1)*(q+r*u2))+(97/32)*E(y1)",
        "coalescing_endpoints":"bounded at each fixed nonpole chart point; no limit of B assumed",
        "kernel_certificate":kernel,
        "S_certificate":s_bounds,
        "full_primitive_certificate":primitive,
        "checks":checks,
        "smallest_tested_nonzero_endpoint_delta":"1/10^100; all operations exact rational",
        "remaining_gap":"Strict signed margin for full principal/corrected root residual exceeding weighted error budget throughout candidate interval; supplied graph identity not proved here",
        "limitations":["handwritten mathematics uncompiled", "no producer files read",
                       "no Lean, oracle, agents, commits, shared history/lessons edits, or model-diversity/sshx verification"],
        "command":"PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.12/libexec/bin/python3 review_r506.py",
        "exit_code":0,
        "python":sys.version.split()[0],"sympy":sp.__version__,
    }
    (HERE/"result.json").write_text(json.dumps(result,ensure_ascii=False,separators=(",",":"))+"\n")
    print(json.dumps({"status":result["status"],"checks":checks,"result":"result.json"},separators=(",",":")))


if __name__=="__main__":
    main()
