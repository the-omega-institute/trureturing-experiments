"""共同振子谱在每个频率的六味累计计数次序与标准带电横向极化符号。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def sign_constants():
    up = (1,0,0,1,0,1)  # u,d,s,c,b,t
    for order in (up,up[::-1]):
        for n in range(1,7):
            count = sum(order[:n])
            assert 2*count>=n-count
    q,w,c = Fraction(23,111),Fraction(134,111),Fraction(218,333)
    cu = q*Fraction(16,9)+c*Fraction(2,3)-w/2
    cd = q*Fraction(4,9)+c*Fraction(2,3)-w/2
    assert (cu,cd,cu/2+cd)==(Fraction(67,333),Fraction(-25,333),Fraction(17,666))


def verify():
    sign_constants()
    root = Path(__file__).resolve().parent
    modes = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))["circle_modes"]()
    physical = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
    y = [arb(physical["CENTERS"][i]) for i in (0,3,4,1,5,2)]
    amplitudes = [5000*v*v for v in y]
    poles = [(arb(3)/10,arb(1)/4),(arb(9)/10,arb(1)/2),(arb(17)/10,arb(1)/4)]
    pi = arb.pi()

    def phase_data(t):
        beta = pi*(t+arb(".5"))
        _,singular = modes(t)
        labels = [(arb(0),3)]+[(v*sign,1) for v in singular for sign in (-1,1)]
        def winding(angle):
            turns = (angle/(2*pi)).floor().unique_fmpz()
            assert turns is not None
            return int(turns)
        shape = sum(p*t/((t-h)*(t+h)) for h,p in poles)
        pole_count = 9*sum(h<t for h,_ in poles)
        common = pole_count+9*(winding(beta)+winding(beta+pi))
        totals,indices = [],[]
        for gain in amplitudes:
            reaction = 3/t-t+gain*shape
            alpha = reaction.atan()
            lifts = [(lam,(lam/(1+reaction**2).sqrt()).acos(),n) for lam,n in labels]
            totals.append(common+sum(n*(winding(beta-alpha+angle)+winding(beta-alpha-angle))
                                     for _,angle,n in lifts))
            residuals = [(reaction-(lam-beta.cos())/beta.sin(),n) for lam,n in labels]
            assert all(not v.contains(0) for v,_ in residuals)
            indices.append(sum(n for v,n in residuals if v<0))
        return totals,indices,shape

    start,_,_ = phase_data(arb(1)/2**20)
    assert len(set(start))==1
    seen = set()
    probes = [arb(k)/97 for k in range(1,241)]
    probes += [acb.zeta_zero(n).imag for n in range(11429,11434)]
    for t in probes:
        totals,indices,shape = phase_data(t)
        assert len({a-b for a,b in zip(totals,indices,strict=True)})==1
        counts = [v-start[0] for v in totals]
        assert min(counts)>=0 and not shape.contains(0)
        direction = 1 if shape<0 else -1
        assert all(direction*(v-u)>=0 for u,v in zip(counts[:-1],counts[1:],strict=True))
        assert 2*(counts[0]+counts[3]+counts[5])>=counts[1]+counts[2]+counts[4]
        if len(set(counts))>1:
            seen.add(direction)
    assert seen=={-1,1}
    print("两种相反的真实计数次序均出现；相位绕数与外导纳惯性一致，探测点数",len(probes))
    print("两传播子下界在 2π 归一中的系数",Fraction(17,666))


if __name__=="__main__":
    verify()
