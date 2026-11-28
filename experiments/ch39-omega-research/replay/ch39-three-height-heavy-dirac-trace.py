"""三射线的十六重 Dirac 平方质量：三高度热迹分离与任意两高度的正解。"""
from fractions import Fraction
from itertools import combinations, pairwise
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

ROOT = Path(__file__).resolve().parent
NUMBERS = (2346292,2346312,4000011)
CHARGES = (1,-4,2,-3,6)
A = (-1,1,1,-1,0)
B = (-2,1,0,0,1)


def trace_polynomial(graph,boundary):
    edges = graph["geo"]["edges"]
    pole,tuned = graph["soft"]["pole"],graph["soft"]["star"]["orbit"]
    degree = [0]*19
    softened = [0]*19
    assert len({tuple(sorted((i,j))) for i,j,_,_ in edges})==len(edges)
    for i,j,_,_ in edges:
        assert i!=j
        weak = pole in (i,j) and (i in tuned or j in tuned)
        for v in (i,j):
            degree[v] += 1
            softened[v] += int(weak)
    # 保留行的对角平方 (d-rδ)² 与非对角模方和 d-2rδ+rδ²。
    rows = [(d*d+d,-2*r*(d+1),r*r+r) for v,(d,r) in enumerate(zip(degree,softened,strict=True))
            if v not in boundary]
    result = tuple(map(sum,zip(*rows,strict=True)))
    return result


def lower_knots(terms,radius):
    # (v−x)₊ 对 x 单调。将结点按系数符号推向相反两端，再向下取系数。
    assert all(w>0 or w<0 for x,w in terms)
    knots = [((x+radius).upper() if w>0 else (x-radius).lower(),w.lower()) for x,w in terms]
    knots.sort(key=lambda p:float(p[0]))
    assert all(x<y for (x,_),(y,_) in pairwise(knots))
    return knots


def hinge(knots,v):
    return sum(w*(v-x) for x,w in knots if x<v)


def check_half(knots,end):
    assert knots[0][1]>0 and knots[0][0]<end<knots[-1][0]
    locations = [x for x,_ in knots[1:] if x<end]+[end]
    assert all(hinge(knots,v)>arb("4e-7") for v in locations)
    return len(locations)


def check_two_nodes(spectra,traces,i,j):
    # 消去两个读数的公共常数后再除以 t(F_j-F_i)，使 t→0 的四列枢轴非奇异。
    delta = traces[j]-traces[i]
    t = arb(10)**-48
    columns = []
    for k in (1,2):
        for r in range(5):
            increments = [sum((-k*t*x).expm1() for x in spectra[h][r]) for h in (i,j)]
            h = 16+increments[0]
            contrast = (increments[0]-increments[1])/(t*delta)
            columns.append([A[r]*h,B[r]*h,A[r]*contrast,B[r]*contrast])
    pivots = (2,4,7,9)
    mat = arb_mat([columns[m] for m in pivots]).transpose()
    rhs = arb_mat([[-sum(col[n] for m,col in enumerate(columns) if m not in pivots)] for n in range(4)])
    weights = mat.solve(rhs).entries()
    assert abs(mat.det()-256)<arb("1e-12")
    assert all(abs(x-1)<arb("1.8e-18") for x in weights)
    print(NUMBERS[i],NUMBERS[j],"双时间四个校正权的最大偏移上界",
          max(abs(x-1).upper() for x in weights).str(9))


def check_three_laplacian_nodes(graph,deltas):
    # 三高度矩矩阵写为范德蒙德矩阵乘固定上三角阵。插值基直接给出前者的逆。
    edges = graph["geo"]["edges"]
    degrees = [sum(v in (i,j) for i,j,_,_ in edges) for v in range(19)]
    pole,tuned = graph["soft"]["pole"],graph["soft"]["star"]["orbit"]
    assert sum(pole in (i,j) and (i in tuned or j in tuned) for i,j,_,_ in edges)==3
    assert max(degrees)==18 and sum(degrees)==270
    assert trace_polynomial(graph,())==(4290,-180,18)
    coefficients = arb_mat([[19,-270,2145],[0,6,-90],[0,0,9]])
    assert coefficients.det()==1026
    inverse_columns = []
    for i,d in enumerate(deltas):
        e,f = [x for j,x in enumerate(deltas) if i!=j]
        denom = (d-e)*(d-f)
        assert not denom.contains(0)
        inverse_columns.append([e*f/denom,-(e+f)/denom,1/denom])
    inverse = coefficients.inv()*arb_mat(inverse_columns).transpose()
    t = arb(10)**-96
    columns = []
    for k in (1,2,3):
        # 正权磁图有 0≤L≤2*dmax。H(kt) 的二阶 Taylor 余项逐高度至多下式。
        tail = (19*(36*k*t)**3/6).upper()
        scaled = []
        for j in range(3):
            err = sum(abs(inverse[j,h]) for h in range(3))*tail/t**j
            scaled.append(k**j+arb(0,err.upper()))
        for a,b in zip(A,B,strict=True):
            columns.append([c*x for x in scaled for c in (a,b)])
    pivots = (2,4,7,9,12,14)
    mat = arb_mat([columns[m] for m in pivots]).transpose()
    rhs = arb_mat([[-sum(col[n] for m,col in enumerate(columns) if m not in pivots)] for n in range(6)])
    weights = mat.solve(rhs).entries()
    assert abs(mat.det()-4)<arb("1e-35")
    error = max(abs(x-1).upper() for x in weights)
    assert error<arb("5.14e-48")
    print("原十九站 L 的共同三时间、六个校正权的最大偏移上界",t.str(3),error.str(9))


def three_height_weights(graph, numbers=NUMBERS):
    heights = [acb.zeta_zero(n).imag for n in numbers]
    assert all(a<b for a,b in pairwise(heights))
    boundary = graph["boundary_sites"]()
    constant,linear,quadratic = trace_polynomial(graph,boundary)
    assert (constant,linear,quadratic)==(3264,-180,18)
    offset = graph["soft"]["point"]["study"]["offset"]
    assert offset>30
    deltas = [(arb(23)/25)*arb(2)**-20/(h*h+offset) for h in heights]
    traces = [constant+d*(linear+d*quadratic) for d in deltas]
    assert all(a<b for a,b in pairwise(traces))
    gamma = (traces[1]-traces[0])/(traces[2]-traces[1])
    assert gamma > 0
    if tuple(numbers) == NUMBERS:
        assert arb(".0000256437") < gamma < arb(".0000256438")
    beta = (arb(1),-1-gamma,gamma)
    return heights,boundary,deltas,traces,beta


def verify():
    graph = run_path(str(ROOT/"ch39-three-ray-chiral-boundary.py"))
    ctx.prec = 320
    heights,boundary,deltas,traces,beta = three_height_weights(graph)
    check_three_laplacian_nodes(graph,deltas)
    spectra = [[graph["high_squares"](graph["laplacian"](q,h),boundary) for q in CHARGES] for h in heights]
    radius = arb(1)/100
    total = 0
    for r,(a,b) in enumerate(zip(A,B,strict=True)):
        sign = -1 if a-2*b>0 else 1
        terms = []
        for i,coefficient in enumerate(beta):
            levels = spectra[i][r]
            assert len(levels)==16 and sum(levels).overlaps(traces[i])
            assert all(x>radius for x in levels)
            terms.extend((x,sign*coefficient) for x in levels)
        left = lower_knots(terms,radius)
        right = lower_knots([(-x,w) for x,w in terms],radius)
        total += check_half(left,arb(150))+check_half(right,arb(-150))
        probes = [arb(38),arb(40),*[x for x,_ in left if 38<x<40]]
        assert all(hinge(left,v)>arb(3)/4 for v in probes)
    assert total==240
    print("三高度分离系数、左右半轴合计试点数",beta[2].str(13),total)
    dimensions = (6,3,3,2,1)
    colour = (Fraction(4,3),)*3+(0,0)
    xi = [2*Fraction(q,6)**2-Fraction(5,12)*casimir for q,casimir in zip(CHARGES,colour,strict=True)]
    assert all(d*x==-(a-2*b) for d,x,a,b in zip(dimensions,xi,A,B,strict=True))
    assert sum(A)==sum(B)==0
    limit = arb_mat([[16,0,16,0],[0,16,0,16],[1,0,2,0],[0,1,0,2]])
    assert limit.det()==256
    for i,j in combinations(range(3),2):
        check_two_nodes(spectra,traces,i,j)


if __name__=="__main__":
    verify()
