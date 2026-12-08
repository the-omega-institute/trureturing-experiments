"""Independent unpaired-parent reconstruction of the original plus wall.

Python >=3.12, python-flint 0.8.0. The Green reconstruction and
straddling-window implication are written mathematical suppliers.
The parent mode reconstructs the independent input and smooth threshold.
The local mode additionally consumes the owner smooth.json radius and
independent signed.json to verify the closed interval with that margin.
"""
import argparse
import hashlib
import importlib.util
import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(50000)


def integer(x):
    n=x.unique_fmpz()
    assert n is not None, x
    return int(n)


def acquire(directory, check_local=False):
    ctx.prec=40000
    start=time.perf_counter()
    b,dd,sigma=1000,2001,1
    pi=arb.pi()
    def V(a,q):
        return sum((arb((a*j)%q)/q*(pi*j/q).cot() for j in range(1,q)),arb(0))
    vb,vd=V(dd,b),V(b,dd)
    p=arb(dd)/b
    kap=(2*pi).log()-arb.const_euler()
    T=((1-p)*p.log()/2+(p+1)*kap/2-pi*(vb+vd)/(2*b))/p.sqrt()
    lam=-1+(1-b)*kap/2+(b+dd)*p.log()/2-pi*(vb-vd)/2
    assert 0<T<arb(13)/10
    Y=lam.exp()
    alpha=arb(1)/b+arb(3)/(2*dd)-T/(4*arb(b*dd).sqrt())
    beta=-arb(30*b*b+17*b+3)/(6*b*b*dd*dd)+T*(4*b+1)/(8*arb(b*dd)**(arb(3)/2))
    z0=Y-alpha
    mint=integer(z0.floor())
    Hlo,Hhi=arb('-0.071292897666346669798626'),arb('-0.071292897666346669759882')
    H=arb((Hlo+Hhi)/2,(Hhi-Hlo).upper()/2)
    cursor=z0-mint+(H-beta-alpha*alpha/2)/Y+arb(0,((lam+8)/Y**2).upper())
    pp,pm,q,rm=0,1,1,0
    digits=[]
    for _ in range(2548):
        cursor=1/cursor
        ai=integer(cursor.floor())
        digits.append(ai)
        pp,pm=ai*pp+pm,pp
        q,rm=ai*q+rm,q
        cursor-=ai
    digest=hashlib.sha256(','.join(map(str,digits)).encode()).hexdigest()
    assert digest=='67a5eb4403e16f3b5c22eed48e252ada110c61b9338591cf8247094a6696ef2d'
    assert pm*q-pp*rm==1 and 0<=rm<q
    ns,ds=1172726393265568745738781,3861021053645569703537428
    s=F(ns,ds)
    yr=mint+(pp+pm*s)/(q+rm*s)
    S=yr.denominator
    A=yr.numerator%S
    assert S==ds*q+ns*rm
    vr=1/yr
    ar=-2*vr*(dd/(dd+2*vr)+b/(b+vr))
    assert ar==-4*vr+(4/(dd+2*vr)+2/(b+vr))*vr*vr
    assert -1<ar<0 and 0<=A<S
    source_input={k:str(v) for k,v in {'A':A,'S':S,'y_num':yr.numerator,'y_den':S,'a_num':ar.numerator,'a_den':ar.denominator}.items()}
    source_input.update({'parent_sigma':sigma,'original_cf_sha256':digest,
                         'chart_P':str(pp),'chart_Pprev':str(pm),'chart_q':str(q),
                         'chart_r':str(rm),'chart_integer':str(mint)})
    (directory/'input.json').write_text(json.dumps(source_input,indent=2)+'\n')
    y=arb(yr.numerator)/arb(S)
    v=1/y
    c,Q=b+v,dd+2*v
    B=arb(b*dd)/(c*Q)
    zeta=v/(dd*c)
    root=(1-zeta).sqrt()
    A2=(2*v/dd).log1p()+(v/c)*(1+(zeta-arb(b)/dd)*(arb(1)/2+zeta/3+zeta*zeta/4)-T*(arb(b)/dd).sqrt()/(1+root)**2)
    Csm=(y.log()-lam+A2)/(B*v*v)
    z4=pi**4/90
    CI=293*z4/3125
    C3=45*z4/192+5*CI/6
    rho=arb(1)/(4*b*(2*b-1))
    assert 0<v<arb(1)/4 and B>arb(1)/2 and abs(zeta)<rho
    EA=v**4/(5*arb(b)**4*dd**3*(1-rho))
    Esm=EA/(B*v*v)+CI*v*v+C3*v**3/b
    w=pi*pi/(24*arb(S)**3)
    win=Y*(y-z0)
    assert abs(win)<1 and Esm<w/16
    threshold_digits=4037
    floor=integer((Csm*arb(10)**threshold_digits).floor())
    out={'bits':ctx.prec,'unpaired_parent_terms':(b-1)+(dd-1),'cf_length':len(digits),'cf_sha256':digest,
         'y_num_digits':len(str(yr.numerator)),'y_den_digits':len(str(S)),
         'exact_chart_identity':'S = ds*q + ns*rm, pm*q - pp*rm = 1',
         'smooth_floor_digits':threshold_digits,'smooth_floor':str(floor),
         'smooth_floor_sha256':hashlib.sha256(str(floor).encode()).hexdigest(),
         'original_T':T.str(40),'Csm':Csm.str(150),'smooth_actual_arithmetic_radius':Csm.rad().str(20),
         'smooth_complete_remainder':Esm.str(30),'pair_window':w.str(30),
         'original_source_window':win.str(30),'log10_Y':(lam/arb(10).log()).str(30),
         'seconds':time.perf_counter()-start,
         'condition':'|F(y)-(Csm-J)| <= Esm from the written complete Green reconstruction'}
    if check_local:
        # Independently consume the owner's candidate radius using THIS unpaired
        # parent and exact chart; source precision is not rerun.
        owned=json.loads((directory.parent/'smooth.json').read_text())
        cert=owned['local_certificate']
        m=arb('1e-57')
        delta=m/(8*Y)
        k=integer((-(q*q*delta).log()/arb(2).log()).ceil())
        assert cert['chart_radius_power_of_two']==k
        radius=F(1,2**k)
        endpoints=[s-radius,s+radius]
        assert endpoints==[F(int(n),int(d)) for n,d in cert['chart_endpoints']]
        assert 0<endpoints[0]<endpoints[1]<1
        values=[mint+(pp+pm*t)/(q+rm*t) for t in endpoints]
        for value in values:
            vv=arb(value.numerator)/arb(value.denominator)
            assert abs(vv-y)<delta and abs(vv-Y)<1 and abs(Y*(vv-z0))<1
        # Global sufficient derivative and remainder bounds, independently of
        # the owner's interval derivative evaluation.
        assert Y>32 and 64/Y**2<=m<=1 and 3+3*lam<=Y
        derivative_bound=(2*Y+3)*2/Y+(Y+arb('1.001'))+arb('0.005')+5*(Y+2)/(b*b*dd*(Y-1)**2)
        assert derivative_bound<Y+6<2*Y
        vmax=1/(Y-1)
        Emax=2*vmax**2/(5*arb(b)**4*dd**3*(1-rho))+CI*vmax**2+C3*vmax**3/b
        assert Emax<4/Y**2
        joint=delta*(3+(1/delta).log())
        variation=2*Y*delta+joint+8/Y**2
        assert variation<m/2
        signed=json.loads((directory/'signed.json').read_text())
        assert arb(signed['conditional_F'])<-m
        out['local_certificate_review']={'exact_endpoint_equalities':2,'endpoint_window_checks':2,
            'radius_power_of_two':k,'physical_radius':delta.str(30),
            'source_joint_modulus':joint.str(30),'total_variation':variation.str(30),
            'required_margin':m.str(30),'derivative_bound_over_Y':(derivative_bound/Y).str(30),
            'uniform_remainder_over_4Yinv2':(Emax*Y**2/4).str(30),
            'conditional_F_upper_on_closed_box':'-5e-58','graph_membership_assumed':False}
    (directory/'parent.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k!='smooth_floor'}),flush=True)


def run_source(directory,p=256):
    path=Path(__file__).resolve().parents[2]/'r501'/'review'/'scalar_flatten.py'
    spec=importlib.util.spec_from_file_location('independent_scalar',path)
    ev=importlib.util.module_from_spec(spec);spec.loader.exec_module(ev)
    ev.run(directory/'input.json',directory/f'source{p}.json',p,2048)


def compare(directory,p=256):
    ctx.prec=18000
    d=json.loads((directory/'parent.json').read_text())
    s=json.loads((directory/f'source{p}.json').read_text())
    n=int(d['smooth_floor']);nd=d['smooth_floor_digits']
    sm=arb(2*n+1)/(2*arb(10)**nd)+arb(0,(arb(10)**(-nd)/2).upper())
    Jfinite=arb(s['finite_approx'])
    analytic=arb(s['analytic_radius'])
    Fv=sm-Jfinite+arb(0,analytic.upper())+arb(0,arb(d['smooth_complete_remainder']).upper())
    w=arb(d['pair_window'])
    result={'conditional_F':Fv.str(40),'source_analytic_radius':s['analytic_radius'],
            'source_arithmetic_radius':s['arithmetic_radius'],'pair_window':d['pair_window'],
            'strict_sign':1 if Fv>0 else -1 if Fv<0 else 0,
            'necessary_straddling_window_excluded':bool(Fv>0 or Fv<-w),
            'condition':d['condition']}
    (directory/'signed.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result),flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['parent','source','compare','local'])
    ap.add_argument('--directory',type=Path,default=Path(__file__).resolve().parent)
    ap.add_argument('--p',type=int,default=256)
    args=ap.parse_args()
    if args.mode in ('parent','local'):acquire(args.directory,args.mode=='local')
    elif args.mode=='source':run_source(args.directory,args.p)
    else:compare(args.directory,args.p)
