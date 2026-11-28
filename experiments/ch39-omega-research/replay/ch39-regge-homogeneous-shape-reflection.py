"""纯齐次的标记方差用三片非度量边长源即可读出。"""
from pathlib import Path
from runpy import run_path

import sympy as sp

folder=Path(__file__).parent
src=run_path(str(folder/"ch39-regge-bernoulli-static-pole.py"))


def verify():
    c,x,u=sp.symbols("c x u")
    H=src["static"]["static_hessian"](c)
    masks=(3,4,7,8,11,12,15)
    coeff=(1,1,-1,1,-1,-1,1)
    w=sp.Matrix([dict(zip(masks,coeff)).get(m,0) for m in range(1,16)])
    keep=src["KEEP"]
    cut=w.extract(keep,[0])
    resp=sp.factor(-(cut.T*H.extract(keep,keep).inv(method="DM")*cut)[0])
    assert sp.cancel(resp.subs(c**2,1-x)-125/(25+x))==0
    # 七边源湮灭所有均匀度量变分。零频用非度量子空间的逆。
    terms=[(i,j) for i in range(4) for j in range(i,4)]
    metric=sp.Matrix(15,10,lambda r,k:(1+int(terms[k][0]!=terms[k][1]))*
                     int(all((r+1)&(1<<j) for j in terms[k])))
    flat=H.subs(c,1)
    assert metric.rank()==10 and metric.T*w==sp.zeros(10,1)
    assert -(w.T*flat.pinv()*w)[0]==5
    short=sp.Matrix([int(m.bit_count() in (1,4)) for m in range(1,16)])
    invariant=4*short-sp.ones(15,1)
    assert metric.T*invariant==sp.zeros(10,1)
    assert flat*invariant==-sp.Rational(11,5)*invariant
    assert invariant.dot(invariant)==55 and w.dot(invariant)==11 and short.dot(invariant)==15
    phase=(2-u-u**-1)/4
    filt=(102-u-u**-1)/100
    assert sp.cancel(filt-(25+phase)/25)==0
    assert sp.cancel(filt**2*125/(25+phase)-(25+phase)/5)==0
    print("裸非度量七边响应 125/(25+x)，齐次值 5；三片滤波的裸反射为零")
    print("归一非度量单态对裸齐次响应的贡献恰为一")


if __name__=="__main__":
    verify()
