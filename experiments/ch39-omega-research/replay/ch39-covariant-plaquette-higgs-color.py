"""从同一基点的两个有向基本方环选择希格斯最低空间中的纯色态。"""
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import arb, ctx

ROOT = Path(__file__).resolve().parent


def check_identity():
    ca,sa,cb,sb,k,s = sp.symbols("ca sa cb sb k s", real=True)
    sx = sp.Matrix([[0,1],[1,0]])
    sy = sp.Matrix([[0,-sp.I],[sp.I,0]])
    sz = sp.diag(1,-1)
    u = ca*sp.eye(2)+sp.I*sa*sx
    v = cb*sp.eye(2)+sp.I*sb*(k*sx+s*sy)
    upper = u*v*u.H*v.H
    lower = u.H*v.H*u*v
    t = (upper-upper.H+lower-lower.H)/(4*sp.I)
    coefficient = -2*(ca*cb-k*sa*sb)*sa*sb*s
    assert (t-coefficient*sz).applyfunc(sp.expand)==sp.zeros(2)
    # k=0 的投影核各站点对都为 I_2/V。求和完成 P_H Q P_H 后，
    # 每一个二阶色核均为 C/V。检查全格的厄米性、幂等性与迹一。
    volume = 13**4
    color = (sp.eye(2)+sz)/2
    constant_kernel = sp.eye(2)/volume
    pure_kernel = volume*constant_kernel*color*constant_kernel
    assert pure_kernel.H==pure_kernel
    assert volume*pure_kernel*pure_kernel==pure_kernel
    assert volume*sp.trace(pure_kernel)==1


def check_zero_momentum_spin_trace():
    j=sp.Matrix([[0,1],[-1,0]])
    sx=sp.Matrix([[0,1],[1,0]])
    sy=sp.Matrix([[0,-sp.I],[sp.I,0]])
    sz=sp.diag(1,-1)
    # 原 Wilson 边的非平凡自旋项与每个 SU(2) 色链都是实四元数线性组合。
    for basis in (sp.eye(2),sp.I*sx,sp.I*sy,sp.I*sz):
        assert j*basis.conjugate()*j.H==basis
    # 任意厄米 P 的反幺正平均遍历全部固定厄米矩阵，特别包括最低谱投影。
    P=sp.zeros(4)
    for a in range(4):
        P[a,a]=sp.Symbol(f"d{a}",real=True)
        for b in range(a):
            x,y=sp.symbols(f"x{a}{b} y{a}{b}",real=True)
            P[a,b]=x+sp.I*y
            P[b,a]=x-sp.I*y
    pair=sp.kronecker_product(j,j)
    fixed=(P+pair*P.conjugate()*pair.H)/2
    reduced=sp.Matrix(2,2,lambda a,b: sum(fixed[2*i+a,2*i+b] for i in (0,1)))
    assert (reduced-sp.eye(2)*sp.trace(fixed)/2).applyfunc(sp.expand)==sp.zeros(2)
    comp1=fixed.extract([0,2],[0,2])
    comp2=fixed.extract([1,3],[1,3])
    assert (comp2-j*comp1.conjugate()*j.H).applyfunc(sp.expand)==sp.zeros(2)


def verify():
    check_identity()
    check_zero_momentum_spin_trace()
    joint=run_path(str(ROOT/"ch39-joint-gauge-yukawa-rh-density.py"))
    ctx.prec=224
    center=[(2*i+1)*arb.pi()/2**24 for i in (16491493,154265)]
    k=(arb(8741547)/12563572).sqrt()
    s=(1-k*k).sqrt()
    for sign in (1,-1):
        alpha,beta=[sign*v+arb(0,arb(1)/1000) for v in center]
        sa,ca=alpha.sin_cos()
        sb,cb=beta.sin_cos()
        d=ca*cb-k*sa*sb
        z=-2*d*sa*sb*s
        assert arb(".0066037")<z<arb(".0069713")
        gap,strength=joint["matter_box"]([sign*v for v in center],arb(1)/1000)
        assert gap>arb(".12508") and strength>arb(".49196")
        print(sign,"色标架系数端点",z.lower().str(13),z.upper().str(13),
              "希格斯动量间隔、纯态及任意迹一色制备 J 下界",gap.str(10),strength.str(10))


if __name__=="__main__":
    verify()
