"""有理单位四元数求积及稀疏、细密角网格的临界体积窗口。"""
from fractions import Fraction as Q
from itertools import product


def nearest_stereographic(x,radial_sq,level):
    # 舍入 L|x|/(1+sqrt(1+|x|²))，用整数与有理数比较半格点。
    low,high = 0,level+1
    while high-low>1:
        m = (low+high)//2
        threshold = Q(2*m-1,2)
        side = level*abs(x)/threshold-1
        if side>=0 and side**2>=1+radial_sq:
            low=m
        else:
            high=m
    return Q(low if x>=0 else -low,level)


def cells(level):
    assert level%2==1
    for axis,sign in product(range(4),(-1,1)):
        for indices in product(range(level),repeat=3):
            x = [Q(2*j+1-level,level) for j in indices]
            radius = sum(t*t for t in x)
            z = [nearest_stereographic(t,radius,level) for t in x]
            z2 = sum(t*t for t in z)
            q = [2*t/(1+z2) for t in z]
            q.insert(axis,sign*(1-z2)/(1+z2))
            yield tuple(q),1/(1+radius)**2


def verify():
    for level in (1,3,5):
        total=mass=Q(0)
        count=0
        for q,w in cells(level):
            assert sum(x*x for x in q)==1 and Q(1,16)<=w<=1
            total+=w
            count+=1
            if q==(1,0,0,0):
                mass+=w
        assert count==8*level**3 and mass>0
        assert mass/total>=Q(1,8*level**3)
    t = Q(4095,4096)**4
    for power in (3840,3584,-1920,-2176):
        p = t**power/(1+t**power)
        print("窗口幂参数",power,"条件概率",float(p))


if __name__=="__main__":
    verify()
