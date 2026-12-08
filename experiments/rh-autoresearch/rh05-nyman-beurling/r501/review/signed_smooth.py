"""Complete unpaired-parent acquisition and a signed residual certificate.

Python>=3.12 and python-flint==0.8.0. The physical Green reconstruction
is an explicit mathematical supplier, not Lean-verified by this program.
"""
import argparse
import hashlib
import importlib.util
import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path
from flint import arb,ctx

assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(40000)


def exact_int(x):
    value=x.unique_fmpz()
    assert value is not None,x
    return int(value)


def acquire(input_path,source_path,output_path):
    ctx.prec=36000
    start=time.perf_counter()
    d=json.loads(Path(input_path).read_text())
    b,dd=1000,1999
    pi=arb.pi()
    def V(a,q):
        # Literal, unpaired sum; every endpoint is included.
        return sum((arb((a*j)%q)/q*(pi*j/q).cot() for j in range(1,q)),arb(0))
    vb,vd=V(dd,b),V(b,dd)
    p=arb(dd)/b
    kappa=(2*pi).log()-arb.const_euler()
    T=((1-p)*p.log()/2+(p+1)*kappa/2-pi*(vb+vd)/(2*b))/p.sqrt()
    Lambda=-1+(1+b)*kappa/2-(b+dd)*p.log()/2+pi*(vb-vd)/2
    Y=Lambda.exp()
    alpha=arb(1)/b+arb(3)/(2*dd)-T/(4*arb(b*dd).sqrt())
    beta=-arb(30*b*b-17*b+3)/(6*b*b*dd*dd)+T*(4*b-1)/(8*arb(b*dd)**(arb(3)/2))
    z0=Y-alpha
    integer=exact_int(z0.floor())
    lo,hi=arb('-0.065344182792074609724000'),arb('-0.065344182792074602330770')
    band=arb((lo+hi)/2,(hi-lo)/2)
    cursor=z0-integer+(band-beta-alpha*alpha/2)/Y+arb(0,(Lambda+8)/Y**2)
    P,Pprev,q,qprev=0,1,1,0
    digits=[]
    for _ in range(2154):
        cursor=1/cursor
        ai=exact_int(cursor.floor())
        digits.append(ai)
        P,Pprev=ai*P+Pprev,P
        q,qprev=ai*q+qprev,q
        cursor-=ai
    cf_hash=hashlib.sha256(','.join(map(str,digits)).encode()).hexdigest()
    assert cf_hash=='af8346306e4b532aa46ecb6a5a20007722911d6dd4580590457544f15744a55f'
    assert Pprev*q-P*qprev==1
    ns,ds=156236169154426616173826106,1553708051589459147811047149
    s=F(ns,ds)
    yr=integer+(P+Pprev*s)/(q+qprev*s)
    assert yr==F(int(d['y_num']),int(d['y_den']))
    S=int(d['S'])
    assert ds*q+ns*qprev==S==yr.denominator
    vr=1/yr
    ar=-2*vr*(1999/(1999+2*vr)+1000/(1000+vr))
    assert ar==F(int(d['a_num']),int(d['a_den']))
    assert yr-yr.numerator//yr.denominator==F(int(d['A']),S)
    y=arb(yr.numerator)/arb(yr.denominator)
    v=1/y
    c,Q=b+v,dd+2*v
    B=arb(b*dd)/(c*Q)
    zeta0=-v/(dd*c)
    root=(1-zeta0).sqrt()
    a=-4*v+(4/Q+2/c)*v*v
    assert a.overlaps(arb(ar.numerator)/arb(ar.denominator))
    A2=(2*v/dd).log1p()+(v/c)*(1+(zeta0-arb(b)/dd)*(arb(1)/2+zeta0/3+zeta0*zeta0/4)
                               -T*(arb(b)/dd).sqrt()/(1+root)**2)
    Csm=(y.log()-Lambda+A2)/(B*v*v)
    zeta4=pi**4/90
    CI=293*zeta4/3125
    C3=45*zeta4/192+5*CI/6
    rho=arb(1)/(4*b*(2*b-1))
    EA=v**4/(5*arb(b)**4*dd**3*(1-rho))
    Esm=EA/(B*v*v)+CI*v*v+C3*v**3/b
    assert Esm<arb(10)**(-4550)
    index=exact_int((Csm*arb(10)**3512).floor())
    index_hash=hashlib.sha256(str(index).encode()).hexdigest()
    assert index_hash=='39dc17cfe20ce6dcb99b69bbc848ced33baa8db1f872cd043b98f33543445043'
    source=json.loads(Path(source_path).read_text())
    Jfinite=arb(source['finite_approx'])
    Jradius=arb(source['analytic_radius'])
    J=Jfinite+arb(0,Jradius.upper())
    Fvalue=Csm-J+arb(0,Esm.upper())
    w=pi*pi/(24*arb(S)**3)
    assert Fvalue<0
    assert Fvalue<-w
    assert arb('-9.240898649278382e-65')<Fvalue<arb('-9.240898649278380e-65')
    assert w<arb(10)**(-3507)
    out={'bits':ctx.prec,'unpaired_parent_terms':(b-1)+(dd-1),'cf_hash':cf_hash,
         'shared_input_sha256':hashlib.sha256(Path(input_path).read_bytes()).hexdigest(),
         'smooth_floor_sha256':index_hash,'Csm':Csm.str(120),
         'smooth_actual_arithmetic_radius':Csm.rad().str(20),
         'smooth_complete_remainder':Esm.str(20),'J_finite':source['finite_approx'],
         'source_complete_analytic_radius':source['analytic_radius'],
         'source_actual_arithmetic_radius':source['arithmetic_radius'],
         'conditional_F_enclosure':Fvalue.str(30),'pair_window_w':w.str(20),
         'log10_pair_window':w.log()/arb(10).log(),
         'F_negative':True,'necessary_pair_window_excluded':True,
         'window_identity':'w = pi^2/(24*S^3), S = ds*q + ns*qprev',
         'condition':'|F(y)-(Csm-J)| <= Esm from the written complete Green reconstruction',
         'seconds':time.perf_counter()-start}
    out['log10_pair_window']=out['log10_pair_window'].str(20)
    Path(output_path).write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out),flush=True)


def reference(output_path):
    ctx.prec=768
    sp=importlib.util.spec_from_file_location('scalar',Path(__file__).with_name('scalar_flatten.py'))
    ev=importlib.util.module_from_spec(sp)
    sp.loader.exec_module(ev)
    count=0
    for A,S in ((0,1),(1,3),(2,5),(3,7),(8,13)):
        for ar in (-1,0,1):
            lm,rn,cut,errors=ev.bounds(A,S,16)
            h=arb(8)/32
            estimate=arb(0)
            for j in range(-lm,rn+1):
                t=(j*h).exp()
                H=ev.scalar(A,S,cut+1,arb(ar),lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())
                estimate+=h*t**3*H/2
            full=arb(0)
            for r in range(1,S+1):
                u=arb((A*r)%S)/S
                B2=u*u-u+arb(1)/6
                B3=u**3-arb(3)*u*u/2+u/2
                full+=B2*arb(2).zeta(arb(r)/S)/S**2-ar*B3*arb(3).zeta(arb(r)/S)/(3*S**3)
            error=sum(errors.values(),arb(0))+full.rad()+estimate.rad()
            assert abs(full-estimate)<error
            assert error<arb(2)**(-16)
            count+=1
    out={'independent_full_Hurwitz_comparisons':count,'p':16,'bits':ctx.prec,'normalization':'P=sum B3(fract(n*x))/(3*n^3)'}
    Path(output_path).write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=['acquire','reference'])
    ap.add_argument('--input')
    ap.add_argument('--source')
    ap.add_argument('--output',required=True)
    args=ap.parse_args()
    if args.mode=='reference':reference(args.output)
    else:acquire(args.input,args.source,args.output)
