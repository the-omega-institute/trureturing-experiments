"""相同单面 Taylor 数据、两面仍按同一迹比统一，但两面共同刚度不同。"""
from fractions import Fraction as F
from math import prod


def example(order):
    # 单态电荷用 q=6Y 计。荷 6 留作基准，荷 270 单独配平。
    charges = [q for q in range(12,6*(order+6),6) if q!=270][:order+2]
    squares = [q*q for q in charges]
    assert len(charges)==order+2
    direction = [F(1,prod(x-y for y in squares if y!=x)) for x in squares]
    for k in range(order+1):
        assert sum(v*x**k for v,x in zip(direction,squares,strict=True))==0
    assert sum(v/x for v,x in zip(direction,squares,strict=True)) == F(-1,prod(-x for x in squares))
    baseline = [1+F(36,x) for x in squares]
    step = min(a/abs(v) for a,v in zip(baseline,direction,strict=True))/2
    # 使 M²<270² V，从而额外的荷 270 面权严格为正。
    moment = sum(a*x for a,x in zip(baseline,squares,strict=True))
    second = sum((a*a+(step*v)**2)*x for a,v,x in zip(baseline,direction,squares,strict=True))
    fixed = F(0) if moment**2<270**2*second else 1+moment
    M = 36*fixed+moment
    V = 36*fixed**2+second
    extra = (270**2*V-M*M)/(2*M*270**2)
    assert extra>0
    mixed = (M+270**2*extra)/36
    # 共轭成对的规范表示 R=(-2, spin 1, (2,1))。
    dimension = 3*(2+1)*(1+1)*(2+1+2)//2
    weak_index = F(1*(1+1),3)
    colour_index = F(2**2+1**2+2*1+3*2+3*1,24)
    assert dimension==45 and weak_index==colour_index==F(2,3)
    assert (-2+2*(2+2*1))%6==0
    total = mixed+extra+fixed+sum(baseline)
    unit = 1/(3*total)
    trivial = F(2,3)
    outputs = []
    for sign in (-1,1):
        singlets = {q:a+sign*step*v for q,a,v in zip(charges,baseline,direction,strict=True)}
        if fixed:
            singlets[6] = fixed
        singlets[270] = extra
        weights = [(unit*mixed,dimension,(4,weak_index,colour_index))]
        weights.extend((unit*b,1,(q*q,0,0)) for q,b in singlets.items())
        assert all(w>0 for w,d,idx in weights)
        assert sum(w for w,d,idx in weights)+trivial==1 and trivial>F(1,2)
        fine = [sum(w*idx[j] for w,d,idx in weights) for j in range(3)]
        # 每个 w 是共轭对总量，两次卷积后的总量为 w²/(2 dim²)。
        squared = [(w**2/(2*d**2),idx) for w,d,idx in weights]
        normalization = trivial**2+sum(w for w,idx in squared)
        coarse = [sum(w*idx[j] for w,idx in squared)/normalization for j in range(3)]
        assert fine[0]==60*fine[1]==60*fine[2] and coarse[0]==60*coarse[1]==60*coarse[2]
        outputs.append((fine[1],coarse[1],normalization))
    (fine1,block1,z1),(fine2,block2,z2) = outputs
    assert fine1==fine2 and block1*z1==block2*z2 and block1!=block2
    assert z2-z1==2*unit**2*step*sum(a*v for a,v in zip(baseline,direction,strict=True))
    if order==3:
        assert F(522,10**11)<abs(block1/block2-1)<F(523,10**11)
    print("相同 Taylor 阶数、单面共同刚度、两个两面共同刚度、相对差",
          2*order+1,*[format(float(v),".12g") for v in (fine1,block1,block2,abs(block1/block2-1))])
    return fine1,block1,block2


if __name__=="__main__":
    for order in (1,2,3,4,8,16,48):
        example(order)
