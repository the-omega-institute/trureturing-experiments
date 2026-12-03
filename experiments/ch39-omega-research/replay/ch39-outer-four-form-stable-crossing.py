"""Enclose the breathing-mode and Wilson-angle Hessian at an actual fixed-charge gauge crossing."""
import argparse
from contextlib import redirect_stdout
from fractions import Fraction
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
N = 2852211511


def certify(sources):
    ctx.prec,ctx.threads=160,1
    outer=run_path(str(sources/"ch39-outer-actual-zero-exact-gauge.py"))
    prior=run_path(str(outer["source"](outer["FLOW"])))
    with redirect_stdout(sys.stderr):
        _,fixed=prior["setup"]()
    records=json.loads(outer["source"](outer["WITNESSES"]).read_bytes())
    row,=[r for r in records["outer_rows"] if r["ordinal"]==N]
    gamma,_,angle,_=outer["clocks"](fixed,row,prior["ball"](Fraction(prior["ETA"])))
    if not arb("93.405e-9") < angle < arb("93.423e-9"):
        raise ArithmeticError("published exact crossing window")
    pi=arb.pi()
    lam=arb(1)/20000000
    temp=arb(29)/21
    tau=temp*lam**2
    h=pi*angle
    rot=acb(0,2*h).exp()
    prime=acb(0,arb(2).log()*gamma).exp()
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    atoms=[prime*w for w in (acb(1),omega,omega.conjugate())]
    arm=acb(-2*h.sin()**2,(2*h).sin())/(temp*lam)
    vel=acb(0,2*pi)*rot/(temp*lam)
    accel=-(2*pi)**2*rot/(temp*lam)
    k=[(arm*z).real for z in atoms]
    kd=[(vel*z).real for z in atoms]
    kdd=[(accel*z).real for z in atoms]
    weights=[m*v.exp() for m,v in zip((7,6,6),k)]
    Z=sum(weights)
    def mean(vals):
        return sum(w*v for w,v in zip(weights,vals))/Z
    logZ=(Z/19).log()
    mk,md=mean(k),mean(kd)
    vk=mean([(v-mk)**2 for v in k])
    vd=mean([(v-md)**2 for v in kd])
    cov=mean([(u-mk)*(v-md) for u,v in zip(k,kd)])
    PW=tau*(12*logZ-5*mk-vk)
    Wd=-tau*md
    Wdd=-tau*(mean(kdd)+vd)
    Wmix=tau*(md-cov)
    # The published diameter-12 shell sum for q_*^{-3} is below 43.31648128.
    J=arb(12)
    shell=arb("43.31648128")
    tail=80/J**2+20/J**4
    moment=J*shell+160/J+80/(3*J**3)
    matter_cap=24*lam**2*153*(shell+tail)/(16*arb(5).sqrt()*pi**6)
    matter_mixed=4*lam**2*153*(12*pi)*moment/(16*arb(5).sqrt()*pi**6)
    Bmix=abs(Wmix)+matter_mixed
    F2=arb("4.2566196").union(arb("33.888472"))
    Bd=F2*angle+Wd
    sine,cosine=(2*h).sin(),(2*h).cos()
    strength=Bd/((1-sine)*2*pi*cosine)
    if not strength>0:
        raise ArithmeticError("positive four-form kinetic strength")
    Edd=strength*(2*pi)**2*(cosine**2+(1-sine)*sine)
    # V/(K M0^12), with b*M0^8 and prescribed V0 in the same units.
    Hxx=PW-matter_cap-16*arb("1e-15")-48*arb("1e-15")
    Hdd=F2+Wdd+Edd
    det=Hxx*Hdd-Bmix**2
    if not (Hxx>0 and Hdd>0 and det>0):
        raise ArithmeticError(("Hessian",Hxx,Hdd,Bmix,det))
    return dict(ordinal=N,angle_nanoturns=(angle*10**9).str(17),prime=2,temperature="29/21",
                four_form_charge=1,strong_gauge_input="1.0583",top_input_bracket=outer["TIGHT_TOP"],
                dressed_strength_interval=[strength.lower().str(17),strength.upper().str(17)],
                scalar_radial_cost_upper=matter_cap.upper().str(17),shell_radial_gain=PW.str(17),
                scalar_mixed_upper=matter_mixed.upper().str(17),shell_mixed=Wmix.str(17),
                bare_positive_eight_term_max="1e-15",vacuum_energy_range=["0","1e-15"],
                radial_diagonal_lower=Hxx.lower().str(17),angular_diagonal_lower=Hdd.lower().str(17),
                mixed_absolute_upper=Bmix.upper().str(17),determinant_lower=det.lower().str(17))


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--sources",type=Path,default=HERE)
    print(json.dumps(certify(cli.parse_args().sources),indent=2))
