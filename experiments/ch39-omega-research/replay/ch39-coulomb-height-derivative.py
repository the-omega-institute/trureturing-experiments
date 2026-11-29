"""用归一调和框和协变格林函数的精确一阶导数检验横截交叉。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

edge = run_path(str(Path(__file__).with_name("ch39-one-electric-edge-crossing.py")))
pub, frame, shell = edge["pub"], edge["F"], edge["shell"]
native = pub["native"]


def lap_pair(q,h):
    lap = shell["laplacian"](q,h)
    diff = acb_mat(19,19)
    geo, soft = shell["geo"],shell["soft"]
    rates = geo["phases"].__globals__
    omega = {724:rates["a"],804:rates["b"]}
    delta_rate = 2*h*(arb(23)/25)*arb(2)**-20/(h*h+soft["point"]["study"]["offset"])**2
    for i,j,length,_ in geo["edges"]:
        if soft["pole"] in (i,j):
            if i in soft["star"]["orbit"] or j in soft["star"]["orbit"]:
                diff[i,i] += delta_rate
                diff[j,j] += delta_rate
                diff[i,j] = diff[j,i] = -delta_rate
        elif length in omega:
            diff[i,j] = lap[i,j]*acb(0,q*omega[length])
            diff[j,i] = diff[i,j].conjugate()
    return lap,diff


def mode_pair(q,h):
    lap,diff = lap_pair(q,h)
    inside = native["INTERIOR"]
    restrict = native["submatrix"]
    modes = native["boundary_embedding"](lap)*frame
    interior_rate = -restrict(lap,inside,inside).solve(restrict(diff*modes,inside,range(3)))
    rate = acb_mat(19,3)
    for j,i in enumerate(inside):
        for k in range(3):
            rate[i,k] = interior_rate[j,k]
    for k in range(3):
        length_squared = sum(abs(modes[i,k])**2 for i in range(19))
        logarithmic_rate = sum((modes[i,k].conjugate()*rate[i,k]).real for i in range(19))/length_squared
        length = length_squared.sqrt()
        for i in range(19):
            rate[i,k] = (rate[i,k]-modes[i,k]*logarithmic_rate)/length
            modes[i,k] /= length
    return modes,rate


def height_derivative(h):
    charges = pub["charges"]
    modes = [mode_pair(q,h) for q in charges]
    kernels = {}
    for q in [0]+[a-b for a,b in combinations(charges,2)]:
        lap,rate = lap_pair(q,h)
        g = (lap+edge["J"]).inv()-edge["J"]/361 if q == 0 else lap.inv()
        kernels[q] = (g,-g*rate*g)
    # 同时沿全部实导数方向做线性替换后，矩阵元对新变量至多五次。
    total = [acb_mat(9,9) for _ in pub["sectors"]]
    for offset,weight in ((-3,-1),(-2,9),(-1,-45),(1,45),(2,-9),(3,1)):
        t = arb(offset)/8
        trial = [m+t*d for m,d in modes]
        green = {q:g+t*d for q,(g,d) in kernels.items()}
        values = pub["blocks_from_modes"](trial,green[0],green,pub["sectors"])
        total = [a+b*weight for a,b in zip(total,values)]
    return [a*8/60 for a in total]


def verify():
    ctx.prec = 160
    a,b = map(arb,("1310647.40186339169","1310647.40186339172"))
    box = a.union(b)
    blocks = pub["full_blocks"](box,frame)
    middle = pub["full_blocks"]((a+b)/2,frame)
    derivative = height_derivative(box)
    slopes = []
    for k in (1,2):
        assert edge["below"](blocks[k],arb(".38")) == 1
        vector = edge["seed"](middle[k])
        _,uncertainty = edge["enclosure"](blocks[k],vector)
        expectation = (edge["adj"](vector)*derivative[k]*vector)[0,0].real
        error = 2*uncertainty*edge["norm"](derivative[k])
        slopes.append(expectation+arb(0,error.upper()))
    delta = slopes[0]-slopes[1]
    print("两个低能字符的高度导数差",delta.str(12))
    assert arb("-.014348") < delta < arb("-.014346")
    sites = shell["geo"]["sites"]
    rotate = [sites.index((y,z,x)) for x,y,z in sites]
    first = (0,2)
    second = tuple(sorted(rotate[i] for i in first))
    third = tuple(sorted(rotate[i] for i in second))
    assert {first,second,third} == {(0,2),(1,3),(4,5)}
    # 窄盒电导导数的区间由单边响应证书重放。
    non_diagonal = arb(".00013627").union(arb(".00013630"))
    d11 = arb("-.00143434").union(arb("-.00143431"))
    d22 = arb("-.00144450").union(arb("-.00144448"))
    displacement = -(d11-d22)/delta
    jacobian = abs(delta)*arb(3).sqrt()*non_diagonal**2/4
    assert arb(".00070") < displacement < arb(".00072")
    assert arb("1.15e-10") < jacobian < arb("1.16e-10")
    print("两条旋转相关原边与高度组成的无迹低能矩阵雅可比绝对值",jacobian.str(10))


if __name__ == "__main__":
    verify()
