"""有界整数弱自旋的刚度可由有限阶群元素的归一化扭转返回值精确重建。"""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

import sympy as sp

ROOT = Path(__file__).resolve().parent


def cubic_twist(model,scale,n):
    slots,weak,_ = model
    # 三阶弱元素的自旋一特征标为 0，自旋零特征标为 1。
    twisted = F(2,3)**n
    ordinary = F(2,3)**n
    for t,multiplicity in slots.items():
        factor = 2*(scale*t/2)**n
        mixed_slots = F(3,2)*weak[t]
        assert mixed_slots.denominator==1 and 0<=mixed_slots<=multiplicity
        twisted += factor*(multiplicity-mixed_slots)
        ordinary += factor*multiplicity
    return twisted/ordinary


def fourier_test(highest, *, integer_only):
    # 整数自旋时 highest=J。两种自旋都允许时 highest=2*j_max。
    order = 2*highest+1 if integer_only else 2*highest
    z = sp.symbols("z")
    cyclotomic = sp.Poly(sp.cyclotomic_poly(order,z),z,domain=sp.QQ)
    spins = range(0,2*highest+1,2) if integer_only else range(highest+1)
    weights = {s:F(s+1+s*s) for s in spins}
    total = sum(weights.values())
    magnetic = {}
    for s,w in weights.items():
        for frequency in range(-s,s+1,2):
            magnetic[frequency] = magnetic.get(frequency,0)+w/((s+1)*total)
    samples = []
    for k in range(order):
        coeff = [F(0)]*order
        for freq,value in magnetic.items():
            coeff[(freq*k)%order] += value
        samples.append(coeff)

    # 偶数阶上 ±highest 合为一个余数，两频率对刚度的乘数相同。
    residues = {}
    for freq,value in magnetic.items():
        residues.setdefault(freq%order,[]).append((freq,value))
    hessian = F(0)
    for r,terms in residues.items():
        mixture = [F(0)]*order
        for k,coeff in enumerate(samples):
            for idx,a in enumerate(coeff):
                mixture[(idx-r*k)%order] += a/order
        poly = sp.Poly.from_list(list(reversed(mixture)),gens=z,domain=sp.QQ)
        exact = poly.rem(cyclotomic)
        assert exact==sp.Poly(sum(v for _,v in terms),z,domain=sp.QQ)
        squares = {freq**2 for freq,_ in terms}
        assert len(squares)==1
        hessian += F(exact.nth(0))*squares.pop()/4
    assert hessian==sum(w*s*(s+2)/12 for s,w in weights.items())/total
    for smaller in range(1,order):
        period = smaller//2 if integer_only and smaller%2==0 else smaller
        assert period//2 < highest
    print("只含整数自旋、次数、单一生成元最小阶、重建刚度",integer_only,highest,order,hessian)


def low_spin_formula():
    # 分别代入自旋 0、1/2、1 的特征标。沿任意归一化混合按分量叠加。
    for rh,rz,w in ((1,1,0),(0,-1,F(1,4)),(F(-1,3),1,F(2,3))):
        assert F(1-rh,2)-F(1-rz,8)==w


def verify():
    original = run_path(str(ROOT/"ch39-isospectral-face-stiffness.py"))
    for jet in (2,7,10):
        scale,(a,b) = original["make_pair"](jet)
        for n in (1,2,3,5):
            ratios = []
            for model in (a,b):
                r = cubic_twist(model,scale,n)
                _,w,_ = original["read"](model,scale,n)
                assert F(2,3)*(1-r)==w
                ratios.append(r)
            if n==2:
                distance = abs(ratios[0]-ratios[1])
                assert distance>0
                bits = 1
                while F(2,2**bits)>=distance:
                    bits += 1
                assert F(2,2**bits)<distance<=F(2,2**(bits-1))
                print("单面一致阶、三阶扭转归一化读数间距、分开闭误差区间所需位数",
                      jet,float(distance),bits)
    low_spin_formula()
    for j in (1,2,3,5,8):
        fourier_test(j,integer_only=True)
        fourier_test(j,integer_only=False)


if __name__=="__main__":
    verify()
