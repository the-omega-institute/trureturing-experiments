"""Projective gap at the Hurwitz reference and at the best real reference ray."""
from pathlib import Path
from runpy import run_path
from flint import acb, arb, arb_series, ctx


def verify(replay):
    ctx.prec,ctx.cap=160,3
    xi=run_path(str(replay/"ch39-six-of-seven-arrival-times.py"))["xi"]
    c=xi(arb_series([arb(1)/2,1],prec=3))
    rate=(c[0]/c[2]).sqrt()
    x=[rate/z.imag for z in acb.zeta_zeros(1,700)]
    tail=1-sum((v*v for v in x),arb(0))
    assert tail>0
    moments=[arb(0),arb(0),arb(0)]
    for v in x:
        h=(arb.pi()*v/2).tanh()
        row=(v/(h*(1+v**2)),2*v*h/(4+v**2),2/(4+v**2))
        for j,val in enumerate(row):
            moments[j]+=v**2*val
    u=x[-1];y=arb.pi()*u/2
    intervals=((2/(arb.pi()*(1+u**2))).union(2*y.cosh()/arb.pi()),
               arb(0).union(u*y.tanh()/2),
               (2/(4+u**2)).union(arb(1)/2))
    sin1,sin2,square=[a+tail*b for a,b in zip(moments,intervals,strict=True)]
    h=(square/4,(sin1-sin2/2)/4,(sin1+sin2/2)/4)
    native=sum(h,arb(0))/2
    best=sum((v*v for v in h),arb(0)).sqrt()
    assert arb("0.218717")<native<arb("0.218719")
    assert arb("0.254238")<best<arb("0.254240")
    assert arb("0.86028")<native/best<arb("0.86029")
    print("Hurwitz",native.lower().str(12),native.upper().str(12))
    print("real",best.lower().str(12),best.upper().str(12))
    print("fraction",(native/best).lower().str(12),(native/best).upper().str(12))


if __name__=="__main__":
    verify(Path(__file__).resolve().parents[1])
