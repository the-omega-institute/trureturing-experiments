"""六次带荷物质跃迁对一个量子超荷磁面的首个响应。"""
from fractions import Fraction as Q
from functools import cache
from itertools import permutations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

base = run_path(str(Path(__file__).with_name("ch39-moving-local-gauss-baryon.py")))
shell = base["shell"]
geo = shell["geo"]
pole = shell["soft"]["pole"]


def face_clock(vertices, h):
    edges = {(i,j):(d,z) for i,j,d,z in geo["edges"]}
    phases = geo["phases"](h)
    flux = acb(1)
    for a,b in zip(vertices, vertices[1:]+vertices[:1]):
        d,z = edges[tuple(sorted((a,b)))]
        u = acb(1) if pole in (a,b) else z*phases.get(d,1)
        flux *= u if a<b else u.conjugate()
    return flux**6


@cache
def visits(stop):
    return tuple(sum(k%3 == e for k in range(stop)) for e in range(3))


def diagonal_response(weights):
    # 固定六个探针步的定向顺序，求和磁面插入的七个位置。
    total = 0
    for insertion in range(7):
        den = 1
        for step in range(1,7):
            inserted = step > insertion
            count = visits(step-int(inserted))
            terms = [Q(3,4)*(n%2)+Q((6*int(inserted)-3*n)**2,36) for n in count]
            energy = sum((value.numerator/w)/value.denominator for value,w in zip(terms,weights))
            den *= energy
        total += 1/den
    return total * (weights[0]*weights[1]*weights[2])**2


def delta(h):
    offset = shell["soft"]["point"]["study"]["offset"]
    return arb(23)/(25*2**20)/(h*h+offset)


def verify():
    # 正反路径的分母积在时间反转且交换磁面步序后相等。
    assert diagonal_response((Q(1),)*3) == Q(43,324)
    for weights in permutations((Q(9,10),Q(4,5),Q(1))):
        assert diagonal_response(weights) == diagonal_response(weights[::-1])
    face = (0,7,14)
    sites = geo["sites"]
    rotation = [sites.index((y,z,x)) for x,y,z in sites]
    rotated = tuple(rotation[i] for i in face)
    fluxes = []
    diagonal = []
    with ctx.workprec(160):
        for n in (2346312,2346344):
            h = acb.zeta_zero(n).imag
            flux = face_clock(face,h)
            assert (flux-face_clock(rotated,h)).contains(0)
            w = 1-delta(h)
            response = diagonal_response((arb(1),arb(1),w))
            fluxes.append(w**2*flux.imag/4)
            diagonal.append(response*flux.real/2)
    assert arb("-0.246274") < fluxes[0] < arb("-0.246272")
    assert arb("0.142082") < fluxes[1] < arb("0.142084")
    assert arb("0.011415") < diagonal[0] < arb("0.011416")
    assert arb("0.054599") < diagonal[1] < arb("0.054600")
    print("定向六步混合读数", *fluxes)
    print("六阶对角线性磁响应系数", *diagonal)


if __name__ == "__main__":
    verify()
