"""用五个正侧时间片在有空间动量的通道识别二余类相关标记的任意正方差。"""
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import acb, arb, ctx

folder = Path(__file__).parent
source = run_path(str(folder/"ch39-regge-bernoulli-static-pole.py"))
kinetic = run_path(str(folder/"ch39-regge-fierz-pauli.py"))


def value(matrix,remove):
    keep = [m-1 for m in range(1,16) if m not in remove]
    block = matrix.extract(keep,keep)
    i=keep.index(2)
    return sp.factor(-block.minor_submatrix(i,i).det(method="domain-ge")/block.det(method="domain-ge"))


def verify():
    u,ell,tau=sp.symbols("u ell tau")
    H=sp.zeros(15)
    for (a,b,delta),v in kinetic["coefficients"]().items():
        H[a,b] += sp.Rational(v,240)*sp.I**sum(delta)*u**(delta[0]-delta[1])
    H=H.applyfunc(sp.cancel)
    s=u**2+u**-2
    den=(s+10)*(5*s+62)
    bare=12*(7*s+86)/den
    assert sp.cancel(value(H,(1,2,4,8))-bare)==0
    # t=pi 时改选不退化的四个规范坐标。
    assert sp.cancel(value(H.subs(u,sp.I),(4,8,5,6))-bare.subs(u,sp.I))==0
    stars,weights=source["deficit_rows"](level_fn=int.bit_count)
    rows=sp.Matrix([[sum(v*sp.I**e for (i,e),v in row.items() if i==j)
                     for j in range(15)] for row in stars.values()])
    W=rows.conjugate().T*sp.diag(*(weights[f] for f in stars))*rows
    response=value(H.subs(u,1)+ell*W,(1,2,4,8))
    difference=(response.subs(ell,sp.I*tau)+response.subs(ell,-sp.I*tau))/2-bare.subs(u,1)
    y=tau**2
    exact=-10000*y*(115200000000*y**3+1145984000*y**2+736840*y+113)/(
        9*(1+1600*y)*(1+14400*y)*((2000*y+3)**2+16900*y))
    assert sp.cancel(difference-exact)==0
    assert sp.expand(den-(5*(u**4+u**-4)+112*(u**2+u**-2)+630))==0
    polynomial=sp.expand(sp.cancel(den**2*bare))
    assert all(abs(term.as_powers_dict().get(u,0))<=6 for term in sp.Add.make_args(polynomial))
    ctx.prec=192
    a=4-2*arb(3).sqrt()
    eta=a*(1-a)/(8*arb.pi()*(4*arb(5).sqrt()-2*arb(15).sqrt())*arb(5).sqrt())
    gain=eta*12**4/10
    p,g=[source["ball_poly"](poly,ell,tau,arb(0)) for poly in response.as_numer_denom()]
    form=((p(acb(0,gain))/g(acb(0,gain))).real-arb(25)/18)/12
    assert arb("-.116")<form<arb("-.115")
    print("横向五片见证在十二周期格上的反射二次型",form.str(16))


if __name__=="__main__":
    verify()
