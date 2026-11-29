"""认证沿 724 钟本征轴的两个正站点幅度，覆盖全部四十倍以内的比值与尺度。"""

import json
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


replay = Path(__file__).resolve().parent
double = run_path(str(replay/"ch39-weyl-double-onsite-strengths.py"))
paired = double["paired"]


@cache
def basis(level, index):
    den = 2**level
    lo,hi = arb(2*index-den)/den,arb(2*index+2-den)/den
    return ((arb(1),arb(1),arb(1)), (lo,(lo+hi)/2,hi), (lo*lo,lo*hi,hi*hi))


def hull(polynomial, x, y):
    first = [[sum(polynomial[i][j]*x[i][k] for i in range(3)) for j in range(3)]
             for k in range(3)]
    return [sum(row[j]*y[j][k] for j in range(3)) for row in first for k in range(3)]


def outside(level, i, j):
    # 交叉相乘后直接比较整数，含等号的边界也必须由符号证书覆盖。
    den = 2**level
    def separated(a,b):
        return (den-a-1)*b > 1600*(a+1)*(den-b)
    return separated(i,j) or separated(j,i)


def verify():
    ctx.prec=256
    data=json.loads((replay/"ch39-weyl-two-amplitude-region.json").read_text())
    witnesses=data["witnesses"]
    polynomials=[]
    for n,x,y,a,b in witnesses:
        assert 35<=n<=58
        paired["path"](n,(x,y),(a,b))
        polynomials.append((double["bivariate"](n,x,y),double["bivariate"](n,a,b)))
    tokens=iter(" ".join(data["quadtree"]).split())
    def tile(level,i,j):
        token=next(tokens)
        if token=="*":
            assert level<20
            return sum(tile(level+1,2*i+dx,2*j+dy) for dx,dy in ((0,0),(1,0),(0,1),(1,1)))
        if token=="0":
            assert outside(level,i,j)
        else:
            index=int(token)-1
            assert 0<=index<len(polynomials)
            negative,positive=polynomials[index]
            x,y=basis(level,i),basis(level,j)
            assert all(c<0 for c in hull(negative,x,y)) and all(c>0 for c in hull(positive,x,y))
        return 1
    leaves=tile(0,0,0)
    assert next(tokens,None) is None
    print("全部正尺度、任一方向不超过四十倍的两站点幅度；覆盖叶数",leaves,"不同动量路径",len(witnesses))


if __name__=="__main__":
    verify()
