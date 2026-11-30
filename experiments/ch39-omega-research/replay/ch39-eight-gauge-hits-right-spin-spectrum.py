"""零温左余域的单位局域顶角，作为作用于全部右手平面波及两自旋的正算子。"""
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
cells = run_path(str(ROOT/"ch39-eight-gauge-hit-yukawa-cells.py"))
src = cells["src"]
zero = (0,0,0,0)


def lowest_projector(matrix):
    levels = sorted((v.real for v in matrix.eig(multiple=True)), key=lambda t:float(t.mid()))
    assert all(a<b for a,b in zip(levels,levels[1:]))
    identity = src["eye"](4)
    projector = identity
    for v in levels[1:]:
        projector = projector*(matrix-v*identity)/(levels[0]-v)
    return projector


def color_projection(k,fields,trig):
    if k==zero:
        return src["eye"](2)
    ids=(*k,-sum(k)%13)
    x,y,z=[sum(row[i]*trig[j][0] for row,j in zip(fields,ids)) for i in (1,2,3)]
    radius=(x*x+y*y+z*z).sqrt()
    assert radius>0
    return (src["eye"](2)-acb_mat([[z,acb(x,-y)],[acb(x,y),-z]])/radius)/2


def spin_response(left, color):
    return acb_mat([[sum(left[2*i+a,2*j+b]*color[b,a] for a,b in product(range(2),repeat=2))
                     for j in range(2)] for i in range(2)])


def verify():
    ctx.prec=288
    modes=[(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4) if k<=tuple(-j%13 for j in k)]
    trig=[(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    grid=cells["fiber"]["grid"]
    spin_j=acb_mat([[0,1],[-1,0]])
    assert spin_j*spin_j.conjugate()==-src["eye"](2)
    for n in sorted(cells["phase_cells"]["expected"]):
        height=cells["phase_cells"]["prime"]["bracket"](n)
        code=cells["phase_cells"]["encode"](cells["fiber"]["shell"],height)
        angles=[(2*j+1)*arb.pi()/2**24 for j in code]
        _,k,_,_,_=grid["certify"](Fraction(1),Fraction(1),*angles,trig,modes)
        pair=sorted({k,tuple(-j%13 for j in k)})
        fields=list(grid["words"](arb(1),*angles))
        colors={h:color_projection(h,fields,trig) for h in pair}
        responses={}
        with patch.dict(src["ground"]["regge"]["native"],dict(zip(("a","b"),angles))):
            terms=src["noncommuting_terms"](arb(1))
            for f in pair:
                left=lowest_projector(src["at_fiber"](f,terms)[0])
                for h in pair:
                    p=tuple((a-b)%13 for a,b in zip(f,h))
                    normal=spin_response(left,colors[h])/2
                    responses[p]=responses.get(p,acb_mat(2,2))+normal
        for p,N in responses.items():
            opposite=tuple(-i%13 for i in p)
            difference=responses[opposite]-spin_j*N.conjugate()*src["adj"](spin_j)
            assert all(v.contains(0) and abs(v)<arb("1e-29") for v in difference.entries())
        neutral=responses[zero].trace().real/2
        assert neutral>0
        remainder=responses[zero]-neutral*src["eye"](2)
        assert all(v.contains(0) and abs(v)<arb("1e-29") for v in remainder.entries())
        if k==zero:
            assert len(responses)==1 and neutral.contains(arb(1)/4)
            print(n,"净秩 2；正特征值/m",neutral.str(12),flush=True)
        else:
            assert len(responses)==3
            side=[]
            for p,N in responses.items():
                if p!=zero:
                    assert N.det().contains(0) and abs(N.det())<arb("1e-29")
                    assert N.trace().real>0
                    side.append(N.trace().real)
            assert side[0].overlaps(side[1]) and (2*neutral+sum(side)).contains(1)
            assert neutral > arb(".48") and side[0]<arb(".02")
            print(n,"净秩 4；两种正特征值/m（重数各二）",neutral.str(12),side[0].str(12),flush=True)


if __name__=="__main__":
    verify()
