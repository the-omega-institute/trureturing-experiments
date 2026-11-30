"""全左手费米子整数荷的局域反常、商群条件、质量项与剩余字符。"""
from dataclasses import dataclass
from math import gcd


@dataclass(frozen=True)
class Multiplet:
    name: str
    color: int   # 0、1、-1 表示单态、基表示、反基表示
    weak: int    # 1 或 2 是弱维数
    q: int       # 6Y
    x: int
    copies: int = 1


def anomalies(fields):
    total = [0]*10
    doublets = 0
    for f in fields:
        color_dim = 1 if f.color == 0 else 3
        assert (2*f.color + 3*(f.weak-1) + f.q) % 6 == 0
        dim = color_dim*f.weak
        # 顺序为 SU3³, SU3²q, SU2²q, q³, grav²q, SU3²X, SU2²X, q²X, qX², X³。
        row = (f.color*f.weak, (f.color!=0)*f.weak*f.q, (f.weak==2)*color_dim*f.q,
               dim*f.q**3, dim*f.q, (f.color!=0)*f.weak*f.x, (f.weak==2)*color_dim*f.x,
               dim*f.q**2*f.x, dim*f.q*f.x**2, dim*f.x**3)
        total = [a+f.copies*b for a,b in zip(total,row)]
        doublets += f.copies*color_dim*(f.weak==2)
    gravity_x = sum(f.copies*(1 if f.color==0 else 3)*f.weak*f.x for f in fields)
    return (*total,gravity_x),doublets


def verify():
    light = [Multiplet("Q",1,2,1,1,3), Multiplet("L",0,2,-3,1,3),
             Multiplet("uc",-1,1,-4,-1,3), Multiplet("dc",-1,1,2,-1,3),
             Multiplet("ec",0,1,6,-1,3), Multiplet("nc",0,1,0,-1,3)]
    heavy = [Multiplet("D+",0,2,3,-6), Multiplet("D-",0,2,-3,-6),
             Multiplet("E+",0,1,6,6), Multiplet("E-",0,1,-6,6),
             Multiplet("N1",0,1,0,6), Multiplet("N2",0,1,0,6)]
    lepton, _ = anomalies(light)
    spectator, _ = anomalies(heavy)
    total,witten = anomalies(light+heavy)
    assert lepton == (0,0,0,0,0,0,12,-216,0,0,0)
    assert spectator == (0,0,0,0,0,0,-12,216,0,0,0)
    assert total == (0,)*11 and witten == 14
    qx={f.name:(f.q,f.x) for f in light+heavy}
    qx.update(H=(3,0), Hbar=(-3,0),S=(0,12),Sbar=(0,-12),R=(0,3))
    def charges(*names):
        return tuple(map(sum,zip(*(qx[name] for name in names))))
    for mass in (("D+","D-","S"),("E+","E-","Sbar"),("N1","N2","Sbar"),
                 ("Q","uc","H"),("Q","dc","Hbar"),("L","ec","Hbar"),("L","nc","H")):
        assert charges(*mass)==(0,0)
    g=gcd(qx["S"][1],qx["R"][1])
    assert g==3 and charges("Q","Q","Q","L")== (0,4) and 4%g==1
    assert all(f.x%g==0 for f in heavy) and all(f.x%g for f in light)
    assert charges("uc","dc","dc","nc","nc","nc","R","R")== (0,0)
    assert all((x**3+y**3)%9==0 for x in range(9) for y in range(9) if (x+y)%3==0)
    # 扭曲线性的混合项系数为 X·c₁(E)；此处 c₁(W)、c₁(det W) 均以 x 计。
    mixed = [heavy[i].q*heavy[i].x*sign for i,sign in enumerate((1,-1,1,-1))]
    assert sum(mixed[:2])==-36 and sum(mixed[2:])==72
    raw, _ = anomalies(light[:-1])
    assert raw[-2:]==(3,3)
    assert [g for g in range(1,13) if 12%g==0 and 4%g!=0] == [3,6,12]
    print("三轻族及νᶜ的十一个反常系数",lepton)
    print("重旁观场的同序系数",spectator,"全谱",total,"左手弱双重态数",witten)
    print("VEV剩余模数",g,"QQQL的剩余荷",4%g,"三份纯五表示的X³模9",raw[-2]%9)


if __name__=="__main__":
    verify()
