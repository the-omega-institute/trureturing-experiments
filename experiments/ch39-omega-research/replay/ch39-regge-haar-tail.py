"""全部 SU(2) 边积分后的临界体积尾、矩门槛和条件概率。"""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


def verify():
    masks = run_path(str(Path(__file__).with_name("ch39-regge-conformal-mode.py")))
    vertices = set(product(range(8),range(4),range(4),range(4)))
    edges = set()
    for v in vertices:
        h,b,c,d = v
        for mask in range(1,16):
            s = masks["step"](mask)
            turns,k = divmod(h+s[0]-s[1],8)
            target = (k,(b+s[1]+4*turns)%4,(c+s[2])%4,(d+s[3])%4)
            assert target in vertices and target!=v
            edges.add(tuple(sorted((v,target))))
    m,n = len(edges),len(vertices)
    angular = 3*m//2
    radial_grid,radial_continuous = (angular-m)//2,(angular+n-m)//2
    assert (m,n,angular,radial_grid,radial_continuous)==(7680,512,11520,1920,2176)
    t = Q(4095,4096)**4
    pg,pc = (1/(1+t**p) for p in (radial_grid,radial_continuous))
    assert Q(8670621,10**7)<pg<Q(8670622,10**7)
    assert Q(8933341,10**7)<pc<Q(8933342,10**7)
    assert Q(262719,10**7)<pc-pg<Q(262720,10**7)
    print("场网格和连续场的临界矩门槛",radial_grid,radial_continuous)
    print("两种尾部条件概率",float(pg),float(pc))


if __name__=="__main__":
    verify()
