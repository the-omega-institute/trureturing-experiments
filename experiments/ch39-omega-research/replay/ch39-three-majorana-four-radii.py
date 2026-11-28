"""用四个正径向背景分离所有带电直线，反演一个零纹理三代马约拉纳块。"""
from functools import reduce

import sympy as sp

y,t = sp.symbols("y t",real=True)
K = (1,2,3)
RADII = (1,4,9,16)


def neutral(N,rad):
    # 对 S†S 作块对角相似变换，去掉 √(xk_i) 后直接取六次特征多项式。
    k = rad*sp.diag(*K)
    gram = k.row_join(N).col_join((N.H*k).row_join(k+N.H*N))
    dm = gram.to_DM(extension=True)
    coeff = [dm.domain.to_sympy(v) for v in dm.charpoly()]
    return sum(v*(y*rad)**(6-i) for i,v in enumerate(coeff))/rad**6


def interpolate(N):
    # 每个斜率有一个带电轻子和两个带色味，各贡献 2、6、6 个平方谱根。
    charged = ((y-4)*(y-7)*(y-11))**14
    full = [sp.Poly(sp.expand(charged*neutral(N,r)),y) for r in RADII]
    common = reduce(sp.gcd,full).monic()
    assert sp.expand(common.as_expr()-charged)==0
    samples = [p.exquo(common).as_expr() for p in full]
    return sp.Poly(sp.interpolate([(sp.Rational(1,r),p) for r,p in zip(RADII,samples)],t),t)


def verify():
    a,b,c = 2,3,4
    u,v = 1+sp.I,2+sp.I
    N = sp.Matrix([[a,u,0],[u,b,v],[0,v,c]])
    result = interpolate(N)
    assert result.degree()==3 and sp.factor(result.nth(0))==sp.prod((y-k)**2 for k in K)
    A = sp.cancel(-result.nth(1)/y)
    B = sp.cancel(result.nth(2)/y**2)
    C = sp.cancel(-result.nth(3)/y**3)
    deltas = [y-i for i in K]
    f = [sp.prod(deltas[:i]+deltas[i+1:]) for i in range(3)]
    magnitudes = [sp.sqrt(A.subs(y,k))/abs(fi.subs(y,k)) for k,fi in zip(K,f)]
    assert magnitudes==[a,b,c]
    off = sp.cancel((A-sum((m*fi)**2 for m,fi in zip(magnitudes,f)))/(2*sp.prod(deltas)))
    u2 = sp.cancel(off.subs(y,K[0])/deltas[2].subs(y,K[0]))
    v2 = sp.cancel(off.subs(y,K[2])/deltas[0].subs(y,K[2]))
    assert (u2,v2)==(2,5)
    d1,d2,d3=deltas
    fixed = (a*c*d2)**2+2*(c*c*u2*d1*d2+u2*v2*d1*d3+a*a*v2*d2*d3)
    left = sp.cancel((B-fixed).subs(y,K[2])/d1.subs(y,K[2])**2)
    right = sp.cancel((B-fixed).subs(y,K[0])/d3.subs(y,K[0])**2)
    cos_u = sp.cancel(((a*b)**2+u2**2-right)/(2*a*b*u2))
    cos_v = sp.cancel(((b*c)**2+v2**2-left)/(2*b*c*v2))
    scale,A0,B0=a*b*c,c*u2,a*v2
    difference=(C-scale**2-A0**2-B0**2+2*scale*(A0*cos_u+B0*cos_v))/(2*A0*B0)
    assert (cos_u,cos_v,difference)==(0,sp.Rational(3,5),sp.Rational(4,5))
    assert C==580 and interpolate(N.conjugate())==result
    one_flip = N.copy()
    one_flip[0,1]=one_flip[1,0]=sp.conjugate(u)
    assert sp.simplify((result-interpolate(one_flip)).as_expr()+256*y**3*t**3)==0
    # 一个有三条不同 Takagi 质量、仅一处非对角零元的块，在前三个背景伪装出同一带电斜率。
    blind = sp.Matrix([[3,sp.sqrt(3)/2,0],[sp.sqrt(3)/2,2,sp.Rational(1,2)],[0,sp.Rational(1,2),1]])
    direct = [sp.Poly(neutral(blind,r),y) for r in RADII]
    assert [p.eval(4)==0 for p in direct]==[True,True,True,False]
    assert reduce(sp.gcd,direct[:3]).monic().as_expr()==y-4
    assert reduce(sp.gcd,direct).monic().as_expr()==1
    print("中性块的三个相位余弦与裸行列式模方",cos_u,cos_v,difference,C)
    print("前三个半径的伪带电斜率，第四个半径将其排除",4,RADII)


if __name__=="__main__":
    verify()
