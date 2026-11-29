"""四阶局域数据在正角色面作用中确定整个一代外尔迹。"""
from fractions import Fraction as Q
from itertools import product


def casimirs(p,q,twice_spin):
    color = Q(p*p+q*q+p*q+3*p+3*q,4)
    weak = Q(twice_spin*(twice_spin+2),3)
    return color,weak


def charge_polynomial(a,b,x):
    return x*(x-36)+a*(16*x+64)+b*(18*x+81)-144*a*b


def contributions(p,q,s,n):
    a,b = casimirs(p,q,s)
    x = n*n
    dimension = (p+1)*(q+1)*(p+q+2)*(s+1)//2
    return [dimension*v for v in (a,b,x,a*a,b*b,a*b,a*x,b*x,x*x)]


def verify():
    weyl = [(1,0,1,1),(0,1,0,-4),(0,1,0,2),(0,0,1,-3),(0,0,0,6)]
    moments = list(map(sum,zip(*(contributions(*rep) for rep in weyl))))
    assert moments == [12,8,120,12,8,6,66,24,2280]
    a,b,x,aa,bb,ab,ax,bx,xx = moments
    assert aa-a == bb-b == 0
    assert xx-36*x+16*ax+64*a+18*bx+81*b-144*ab == 0
    # 化简后的四个多项式逐项（从常数到二次项）。
    reduced = ((0,-36,1),(64,-20,1),(81,-18,1),(1,-2,1))
    for (a,b),coeff in zip(((0,0),(1,0),(0,1),(1,1)),reduced):
        for x in (0,1,2):
            assert charge_polynomial(a,b,x) == sum(c*x**i for i,c in enumerate(coeff))
    # 被两个 Casimir 过滤后，代表性电荷区间上的核与表示及其对偶。
    admitted = set()
    for (p,q),s,n in product(((0,0),(1,0),(0,1)), range(2), range(-60,61)):
        if (2*(p-q)+3*s+n)%6:
            continue
        a,b = casimirs(p,q,s)
        value = charge_polynomial(a,b,n*n)
        assert value>=0
        if value==0:
            admitted.add((p,q,s,n))
    assert admitted == set(weyl) | {(q,p,s,-n) for p,q,s,n in weyl} | {(0,0,0,0)}
    a,b,x,aa,bb,ab,ax,bx,xx = moments
    quark = ab
    lepton = b-quark
    up = (ax-quark-4*(a-quark))/12
    down = a-quark-up
    singlet = (x-quark-16*up-4*down-9*lepton)/36
    assert (quark,up,down,lepton,singlet) == (6,3,3,2,1)
    for lo,hi in ((5,7),(4,8),(3,9)):
        fraction = Q(hi**2-36,hi**2-lo**2)
        left,right = 36*fraction/lo**2, 36*(1-fraction)/hi**2
        assert left*lo**2+right*hi**2==36
        assert left*lo**4+right*hi**4==36**2
        assert left*lo**6+right*hi**6!=36**3
    print("二阶及四阶 Casimir 矩",*moments)
    print("支持由三个非负检验确定，五个表示类的维数权重为 6、3、3、2、1。")


if __name__=="__main__":
    verify()
