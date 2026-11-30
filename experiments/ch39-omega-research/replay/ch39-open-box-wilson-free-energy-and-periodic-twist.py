"""开盒四次场的严格强度差与十三格平行扭曲的绕数二阶矩。"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb

root = Path(__file__).resolve().parent
native = run_path(str(root/"ch39-native-loop-axis-torque.py"))
radial = run_path(str(root/"ch39-joint-torque-return-resolvent.py"))


def open_rational():
    # 此部分只接受通带已经认证的 1-|半迹|>9/5000。
    tmin,tmax = F(41,50),F(173,50)
    assert 64/tmin<81 and tmax<4
    assert (2+9+72/tmin)/(F(2,3))<150
    assert (80-9)**2>81+8*(3+4*150)
    lower = tmin*F(9,5000)/80**4
    assert lower>F(1,30000000000)
    return lower


def remainder(phi,n):
    steps = (phi*n/(2*arb.pi())+arb(1)/2).floor().unique_fmpz()
    assert steps is not None
    return phi-2*arb.pi()*steps/n


def winding_cost(tlo,thi,da,db):
    z,eta = radial["local_weights"](tlo)
    constant = (1-eta)*(9+eta)*z*z
    trig = [(2*arb.pi()*j/13).sin_cos() for j in range(13)]
    moment = arb(0)
    for k in product(range(13),repeat=4):
        a,b,c,d = [trig[j] for j in k]
        fifth = trig[(-sum(k))%13]
        adjacency = 2*(a[1]+b[1]+c[1]+d[1]+fifth[1])
        first = -2*(da*(a[0]-c[0])+db*(b[0]-d[0]))
        second = -2*(da*da*(a[1]+c[1])+db*db*(b[1]+d[1]))
        denominator = 1-z*adjacency+constant
        assert denominator>0
        term = z*first/denominator
        moment += -z*second/denominator-term*term
    return thi*moment/(13**4*eta*eta)


def verify():
    a,b,_,h,_,_ = native["torque"](39)
    s = 1-native["axis"]**2
    q = 1-2*h*s
    gauge = 8*h*s*(1+2*(2-a*a-b*b)-4*h*s)
    assert 0<q<1-arb(9)/5000 and gauge>arb(".00898805")
    print("开盒每胞标量强度差的纯有理下界",open_rational())
    alpha,beta = a.acos(),b.acos()
    thi = arb("3.46")
    m = (1+(1+4*thi).sqrt())/2
    admitted = []
    for n in range(2,104):
        da,db = (remainder(t,n) for t in (alpha,beta))
        cost = 4*m*(2-da.cos()-db.cos())
        assert not (gauge-cost).contains(0)
        if gauge>cost:
            admitted.append(n)
    assert admitted==[*range(24,31),*range(48,61),*range(71,104)]
    assert 4*m*arb.pi()**2/104**2<gauge
    print("0<T≤3.46 的周期盒充分尺寸",[24,30],[48,60],"以及 N≥71")
    da,db = (remainder(t,13) for t in (alpha,beta))
    bound = winding_cost(arb("3.42"),thi,da,db)
    assert 0<bound<arb(".007770") and gauge-bound>arb(".00121")
    print("十三格3.42≤T≤3.46的扭曲代价上界、联合自由能优势下界",
          bound.upper().str(14),(gauge-bound).lower().str(14))


if __name__=="__main__":
    verify()
