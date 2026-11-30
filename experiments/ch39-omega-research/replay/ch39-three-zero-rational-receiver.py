"""七个定点整数码到五链轴角的有理区间反演，只使用 Python 标准库。"""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from runpy import run_path

geometry = run_path(str(Path(__file__).with_name("ch39-integer-wilson-prime-bands.py")))
height_codes = (15541294648755, 23113977022397, 27499728730020)
sensor_codes = (18800471937635, 8991405531222, 96499946455, -1099486784646)
grid = 1<<96
point = lambda q: (q,q)
add = geometry["plus"]
times = geometry["times"]


def enclosure(lo, hi):
    return Q((lo*grid)//1,grid), -Q((-hi*grid)//1,grid)


def product(a,b):
    ends = [u*v for u in a for v in b]
    return enclosure(min(ends),max(ends))


def power(a,n):
    lo,hi = a
    ends = [lo**n,hi**n]
    return enclosure(0 if n%2==0 and lo<=0<=hi else min(ends), max(ends))


def trig(z, sinc=False):
    mid = sum(z)/2
    rad = (z[1]-z[0])/2
    assert abs(mid)<16
    # 在中点用 56 个有理项；sinc 为 sin(x)/x 的可去延拓。
    value = sum((-mid**2)**k/factorial(2*k+1) for k in range(56))
    err = abs(mid)**112/factorial(113)
    if not sinc:
        value *= mid
        err *= abs(mid)
    err += rad  # sin 的 Lipschitz 常数为 1，sinc 至多为 1/2。
    return enclosure(max(Q(-1),value-err),min(Q(1),value+err))


def coded(k):
    return Q(2*k-1,1<<41),Q(2*k+1,1<<41)


def rows():
    arcs = [enclosure(*geometry["arc"](d,bits=84,terms=56)) for d in (244,724,804)]
    a,b = [add(x,times(-1,arcs[0])) for x in arcs[1:]]
    step = times(Q(1,12),add(b,times(-1,a)))
    data = []
    for code in height_codes:
        h = coded(code)
        x,y = [power(trig(product(w,h)),2) for w in (a,b)]
        xy = product(x,y)
        p = times(8,product(xy,add(point(1),times(2,add(x,y)))))
        q = times(-32,power(xy,2))
        data.append((h,p,q))
    matrix = []
    for center in (0,128,256,512):
        row = [point(Q(1)),point(Q(0)),point(Q(0)),point(Q(0))]
        for h,p,q in data:
            weights = [power(trig(product(step, add(h,point(k))),sinc=True),12) for k in (-center,center)]
            w = add(*weights)
            for j,col in enumerate((point(Q(1)),p,q),1):
                row[j] = add(row[j],product(w,col))
        matrix.append(row)
    return matrix


def inverse(a):
    tab = [list(row)+[Q(i==j) for j in range(4)] for i,row in enumerate(a)]
    for k in range(4):
        j = next(j for j in range(k,4) if tab[j][k])
        tab[k],tab[j] = tab[j],tab[k]
        pivot = tab[k][k]
        tab[k] = [v/pivot for v in tab[k]]
        for i in range(4):
            if i != k:
                factor = tab[i][k]
                tab[i] = [v-factor*w for v,w in zip(tab[i],tab[k])]
    return [row[4:] for row in tab]


def dot(row, intervals):
    lo = hi = Q(0)
    for c, pair in zip(row,intervals):
        a,b = times(c,pair)
        lo,hi = lo+a,hi+b
    return lo,hi


def size(pair):
    return max(abs(pair[0]),abs(pair[1]))


def verify():
    b = rows()
    c = inverse([[sum(v)/2 for v in row] for row in b])
    y = [coded(k) for k in sensor_codes]
    x0 = [sum(v*sum(w)/2 for v,w in zip(row,y)) for row in c]
    residual = [add(v,times(-1,dot(x0,row))) for row,v in zip(b,y)]
    max_residual = max(size(dot(row,residual)) for row in c)
    columns = list(zip(*b))
    norm = max(sum(size(add(point(int(i==j)),times(-1,dot(row,col))))
                   for j,col in enumerate(columns)) for i,row in enumerate(c))
    assert norm < Q(1,10000)
    delta = max_residual/(1-norm)
    assert x0[2]>delta and x0[3]>delta
    lo,hi = (x0[3]-delta)/(x0[2]+delta),(x0[3]+delta)/(x0[2]-delta)
    reference = Q(3822025,12563572)
    tol = max(abs(lo-reference),abs(hi-reference))
    assert tol < Q(1,100000)
    print("有限有理反演的平方正弦区间（乘千万向外取整）",
          (lo*10**7)//1,-((-hi*10**7)//1))


if __name__ == "__main__":
    verify()
