"""全体未扭转卷积返回读数和任意有限阶单面数据一致的两种规范作用。"""
from collections import Counter
from fractions import Fraction as F

DIM = 45
REPLICAS = DIM**2
HALF = (REPLICAS-1)//2


def geometry(jet):
    if jet<2:
        raise ValueError("指定阶数至少为二")
    count = 2**(jet+1)
    stride = count+1
    spread = 6*REPLICAS*stride
    variance = 12*stride**2*HALF*(HALF+1)
    mean = F(variance+24,8)
    base = mean-F(spread*(count-1),2)
    assert base.denominator==1 and base%6==0
    assert base-6*stride*HALF>270
    assert spread>12*stride*HALF
    assert 8*mean-24==variance
    return count,int(base),spread,variance


def make_pair(jet):
    count,base,spread,variance = geometry(jet)
    signs = [(-1)**j.bit_count() for j in range(count)]
    assert all(sum(h*j**k for j,h in enumerate(signs))==0 for k in range(jet+1))
    result = []
    for mixed_varies in (True,False):
        # 按维数平方给卷积本征值计重。键用共轭对总权除以 d²；
        # 每个表示的真实卷积本征值还要乘共同归一化 u/2。
        slots,weak,charge = Counter(),Counter(),Counter()
        for j,h in enumerate(signs):
            center = base+spread*j
            varied = 1+F(h,2)
            tm,ts = (varied,F(1)) if mixed_varies else (F(1),varied)
            slots[tm] += REPLICAS
            slots[ts] += REPLICAS
            weak[tm] += REPLICAS*F(2,3)
            charge[tm] += REPLICAS*(center+4)**2
            charge[ts] += REPLICAS*(center**2+variance)
        result.append((slots,weak,charge))

    def deficit(model,n):
        slots,weak,charge = model
        return sum(t**n*(charge[t]-60*weak[t]) for t in slots)
    assert result[0][0]==result[1][0]
    m,v = (deficit(result[0],n) for n in (1,2))
    assert m==deficit(result[1],1) and v==deficit(result[1],2) and min(m,v)>0
    pad = 1
    while (m+36*pad)**2 >= 270**2*(v+36*pad**2):
        pad *= 2
    m += 36*pad
    v += 36*pad**2
    t = (270**2*v-m**2)/(2*m*270**2)
    d = (m+270**2*t)/36
    assert t>0 and d>0
    for slots,weak,charge in result:
        for q,dim,weight in ((6,1,F(pad)),(270,1,t),(-2,DIM,d)):
            key = weight/dim**2
            slots[key] += dim**2
            if dim==DIM:
                weak[key] += dim**2*F(2,3)
            charge[key] += dim**2*q*q
    assert result[0][0]==result[1][0]
    for model in result:
        assert deficit(model,1)==deficit(model,2)==0
    slots = result[0][0]
    u = F(1,3)/sum(t*size for t,size in slots.items())
    return u,result


def read(model,u,n):
    slots,weak,charge = model
    mass = {t:2*(u*t/2)**n for t in slots}
    z = F(2,3)**n+sum(mass[t]*size for t,size in slots.items())
    w = sum(mass[t]*weight for t,weight in weak.items())/z
    y = sum(mass[t]*weight for t,weight in charge.items())/(36*z)
    return z,w,y


def verify():
    for jet in (2,7,10):
        u,(a,b) = make_pair(jet)
        za,wa,ya = read(a,u,1)
        assert za==1 and (za,wa,ya)==read(b,u,1) and 3*ya==5*wa
        for n in (2,3,5,16):
            za,wa,ya = read(a,u,n)
            zb,wb,yb = read(b,u,n)
            assert za==zb and wa>wb
            # 共轭成对的弱 Hessian 以 2/3 计；半数正号、半数负号。
            exact = F(4,3)*REPLICAS*(u/2)**n*2**jet*(F(3,2)**n+F(1,2)**n-2)
            assert (wa-wb)*za == exact
            if n==2:
                assert 3*ya==5*wa and 3*yb==5*wb
                print("单面一致阶、两面公共返回值、两面弱刚度相对差",
                      jet,float(za),float(wa/wb-1),flush=True)


if __name__=="__main__":
    verify()
