"""全径向等谱的两种满马约拉纳纹理，检验电子通道和低能轻子 CP。"""
from pathlib import Path
from runpy import run_path

import sympy as sp


def square_abs(z):
    return sp.expand(z*z.conjugate())


def neutral_invariants(m):
    adj = m.adjugate()
    d = [square_abs(m[i,i]) for i in range(3)]
    r = [square_abs(m[j,k]) for j,k in ((1,2),(0,2),(0,1))]
    def b(s):
        z = (s+1,s,s-1)
        return sum(square_abs(adj[i,j])*z[i]*z[j] for i in range(3) for j in range(3))
    constant = b(0)
    return sp.Matrix([*d,sum(r),sum(k*v for k,v in enumerate(r,1)),
                      (b(1)+b(-1))/2-constant,(b(1)-b(-1))/2,constant,square_abs(m.det())])


def jacobian(m):
    directions = []
    for i in range(3):
        directions.append(sp.eye(3)[:,i]*sp.eye(3)[i,:])
    for i,j in ((1,2),(0,2),(0,1)):
        e = sp.zeros(3)
        e[i,j] = e[j,i] = 1
        directions.extend((e,sp.I*e))
    # 各不变量沿实坐标的次数至多六，用七点差分精确求导。
    cols = []
    for e in directions:
        samples = [neutral_invariants(m+k*e) for k in (-3,-2,-1,1,2,3)]
        col = sum((a*v for a,v in zip((-1,9,-45,45,-9,1),samples,strict=True)),sp.zeros(9,1))
        cols.append(col/60)
    return sp.Matrix.hstack(*cols)


def verify():
    root = Path(__file__).resolve().parent
    neutral = run_path(str(root/"ch39-three-majorana-four-radii.py"))["neutral"]
    m = sp.Matrix([[1,5,1-4*sp.I],[5,5,3+4*sp.I],[1-4*sp.I,3+4*sp.I,1]])
    n = m[::-1,::-1]
    assert m.det()==n.det()==252-64*sp.I
    assert neutral_invariants(m)==neutral_invariants(n)
    for block in (m,n):
        assert abs(jacobian(block).det())==1400058675200000
    x = sp.symbols("x",positive=True)
    assert sp.cancel(neutral(m,x)-neutral(n,x))==0

    z = sp.symbols("z",positive=True)
    k = sp.diag(1,2,3)
    base = z*sp.eye(3)+k
    denominator = z**6+173*z**5+7866*z**4+97506*z**3+28417*z**2+2005*z+36
    # z 此处亦可取 p_E²/x；去掉共同正分母后直接检验任意径向。
    radial_reads = []
    for block in (m,n):
        schur = x*base+block.H*(z*base.inv())*block
        radial_reads.append(sp.cancel(-base.det()*(block*schur.adjugate())[0,0]/(z+1)))
    radial_difference = sp.Poly(sp.expand(square_abs(radial_reads[0])-square_abs(radial_reads[1])),x,z)
    assert all(coefficient>0 for coefficient in radial_difference.coeffs())
    reads = []
    cp = []
    d = sp.diag(1,sp.sqrt(2),sp.sqrt(3))
    light = []
    for block in (m,n):
        q = base+block.H*(z*base.inv())*block
        assert sp.cancel(base.det()*q.det()-denominator)==0
        reads.append(sp.cancel(-(block*q.adjugate())[0,0]/((z+1)*q.det())))
        eff = d*block.inv()*d
        light.append(square_abs(eff[0,0]))
        h = sp.simplify(eff*eff.H)
        cp.append(sp.simplify(sp.im(h[0,1]*h[1,2]*h[2,0])))
        t = sp.symbols("t")
        expected = 67600*t**3-23800*t**2+1873*t-36
        assert sp.expand(h.charpoly(t).as_expr()*67600-expected)==0
    difference = sp.cancel(reads[0]*reads[0].conjugate()-reads[1]*reads[1].conjugate())
    numerator = z**6+175*z**5+8124*z**4+104558*z**3+45071*z**2+4563*z+108
    assert sp.cancel(difference-320*z*numerator/denominator**2)==0
    assert light==[sp.Rational(9,845),sp.Rational(1,169)]
    assert cp==[sp.Rational(3279,28561000),sp.Rational(1887,28561000)]
    print("两个分支的电子有效质量平方及轻子 CP 三重积",light,cp)
    print("单位欧氏平方动量的电子传播强度",*[square_abs(a.subs(z,1)).factor() for a in reads])


if __name__=="__main__":
    verify()
