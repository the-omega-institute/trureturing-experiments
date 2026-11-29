"""两支动量的全简并空间、均匀四次势的排斥与最小谐波混合。"""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

previous = run_path(str(Path(__file__).with_name("ch39-clock-torque-jump.py")))


def verify():
    a,b,h,c,single,root = previous["crossing"]()
    eye = acb_mat([[1,0],[0,1]])
    z = acb_mat([[1,0],[0,-1]])
    x = acb_mat([[0,1],[1,0]])
    u = a.cos()*eye+acb(0,a.sin())*z
    v = b.cos()*eye+acb(0,b.sin())*(c*z+(1-c*c).sqrt()*x)
    w = v*u*v.conjugate().transpose()*u.conjugate().transpose()
    def pauli(m):
        return (m.trace().real/2,m[0,1].imag,m[0,1].real,m[0,0].imag)
    U,V,W = [pauli(m) for m in (u,v,w)]
    top = 2*single+W[0]
    momenta = {(1,0,15,0),(15,0,1,0),(1,1,15,15),(15,15,1,1)}
    co = [(j*h).cos() for j in range(16)]
    si = [(j*h).sin() for j in range(16)]
    runner = arb(0)
    for idx in product(range(16),repeat=4):
        i,j,k,t = idx
        f = (-sum(idx))%16
        avg = (co[i]+co[k])*U[0]+(co[j]+co[t])*V[0]+co[f]*W[0]
        vec = [(si[i]-si[k])*U[b]+(si[j]-si[t])*V[b]+si[f]*W[b] for b in (1,2,3)]
        spread = sum(s*s for s in vec).nonnegative_part().sqrt()
        if idx in momenta:
            assert (avg+spread-top).contains(0)
            candidate = avg-spread
        else:
            candidate = avg+spread
        runner = max(runner,candidate.upper())
    gap = top-runner
    dot_axes = (a.sin()+c*b.sin())/root
    overlap = ((1+dot_axes)/2).sqrt()
    cost = 1-dot_axes
    eps = arb(1)/100000
    splitting = eps*overlap - eps**2/(gap-2*eps)
    assert gap > arb(".0209") and cost > arb(".036")
    assert splitting > arb(".0000099")
    print("剩余动量间隙、四次势的最优混合成本系数与调制后的两对谱隙下界",
          gap.str(14), cost.str(14), splitting.str(14))


if __name__ == "__main__":
    verify()
