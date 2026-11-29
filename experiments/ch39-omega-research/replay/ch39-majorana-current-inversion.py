"""用味分辨的复轻子数破坏传播矩阵重建完整马约拉纳质量块。"""
from itertools import product

import sympy as sp


def reduced_readout(t,radial):
    eye = sp.eye(t.rows)
    return (t/sp.sqrt(radial))*(eye+t.H*t/radial).inv()


def verify():
    i = sp.I
    # 固定 p_E²/x=1，取 1+k_i 的正平方根为 (2,3,4)。
    metric = sp.diag(2,3,4)
    k = metric**2-sp.eye(3)
    m = sp.Matrix([[1,5,1-4*i],[5,5,3+4*i],[1-4*i,3+4*i,1]])
    singular = sp.Matrix([[1,i,0],[i,-1,0],[0,0,2]])
    for block in (m,singular,sp.zeros(3)):
        t = metric.inv()*block*metric.inv()
        values = []
        for x in (1,4):
            shape = sp.sqrt(x)*k.applyfunc(sp.sqrt)
            full = sp.zeros(3).row_join(shape).col_join(shape.row_join(block))
            raw = ((x*sp.eye(6)+full.H*full).inv()*full.H)[:3,:3]
            aroot = sp.sqrt(x)*metric
            normal = -sp.sqrt(x)*aroot*shape.inv()*raw*shape.inv()*aroot
            expected = reduced_readout(t,x)
            assert (normal-expected).applyfunc(sp.simplify)==sp.zeros(3)
            values.append(sp.sqrt(x)*expected.pinv())
        reconstructed = ((4*values[0]-values[1])/3).H
        assert (metric*reconstructed*metric-block).applyfunc(sp.simplify)==sp.zeros(3)

    t0,t1 = sp.diag(2,3,0),sp.diag(sp.Rational(1,2),3,0)
    assert reduced_readout(t0,1)==reduced_readout(t1,1)
    assert reduced_readout(t0,4)!=reduced_readout(t1,4)
    # 三个归一读数奇异值互异且已知的奇异值积不为一时，选择唯一。
    low = [sp.Rational(1,2),sp.Rational(1,3),sp.Rational(1,5)]
    options = [sp.prod(v**s for v,s in zip(low,sign,strict=True)) for sign in product((-1,1),repeat=3)]
    assert len(set(options))==8
    limit = sp.Rational(1,2)
    assert (1+limit**2)**2/(1-limit**2)==sp.Rational(25,12)
    print("满秩、秩二、零矩阵的两点精确重建及定标单点的误差常数均成立")


if __name__=="__main__":
    verify()
