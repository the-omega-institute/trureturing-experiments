"""以希格斯色投影和 GW 左外尔余域的最低谱投影认证单位局域汤川顶角。"""
from fractions import Fraction
from functools import cache
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
MODES = ((1,12,12,1), (5,7,8,6), (5,2,8,11), (0,3,0,10),
         (2,6,11,7), (6,10,7,3), (4,12,9,1), (2,10,11,3), (2,7,11,6))


def weight(k,t,source,fermion_mode=None):
    words,_ = source["ground"]["links"](t)
    indices = (*k,-sum(k)%13)
    trig = [(2*arb.pi()*j/13).sin_cos() for j in indices]
    axis = [sum(w[1][i]*angle[0] for w,angle in zip(words,trig)) for i in range(3)]
    x,y,z = axis
    rad = (x*x+y*y+z*z).sqrt()
    assert rad>0
    ident2,ident4 = source["eye"](2),source["eye"](4)
    direction = acb_mat([[z,acb(x,-y)],[acb(x,y),-z]])/rad
    color = (ident2-direction)/2
    m = sum(w[0]*angle[1] for w,angle in zip(words,trig))+rad-4
    assert 0<m<1
    terms = source["noncommuting_terms"](t)
    block,_ = source["at_fiber"](k if fermion_mode is None else fermion_mode,terms)
    eigen = block.eig(multiple=True)
    assert len(eigen)==4 and all(x.imag.contains(0) for x in eigen)
    values = sorted((x.real for x in eigen),key=lambda x:float(x.mid()))
    assert 0<values[0]<values[1]<values[2]<values[3]<4
    projector = ident4
    for higher in values[1:]:
        projector = projector*(block-higher*ident4)/(values[0]-higher)
    meas = (projector*source["kron"](ident2,color)).trace()
    assert meas.imag.contains(0)
    return meas.real,m,values[1]-values[0]


def verify(source):
    grid = run_path(str(ROOT/"ch39-holdout64-finite-prime-dyadic-ground.py"))
    hardy = run_path(str(ROOT/"ch39-prime-hardy-gram-gauge.py"))
    ctx.prec = 256

    @cache
    def sign(q):
        return hardy["sign"](grid["real"](q))

    assert grid["count"](10)==0 and grid["count"](51)==10
    _,boxes = grid["initial_boxes"](10,51,10,sign)
    assert len(boxes)==10
    for n,((lo,hi),k) in enumerate(zip(boxes,MODES),1):
        while hi-lo>Fraction(1,2**145):
            mid = (lo+hi)/2
            if sign(mid)==sign(lo):
                lo = mid
            else:
                hi = mid
        assert sign(lo)*sign(hi)<0
        t = grid["real"](lo).union(grid["real"](hi))
        f,m,gap = weight(k,t,source)
        g,_,_ = weight(tuple(-j%13 for j in k),t,source)
        assert (f-g).contains(0) and abs(f-g)<arb("1e-12")
        assert arb(".9779")<f<1 and gap>arb("4.2e-8")
        assert (m*f).sqrt()>arb(".65")
        print(n,"最低线的色投影、凝聚模方、双通道各非零奇异值、四维块首隙",
              f.str(13),m.str(13),(m*f).sqrt().str(13),gap.str(10),flush=True)


if __name__=="__main__":
    zero = acb.zeta_zero

    def reference(n):
        assert n==35
        return zero(n)

    with patch.object(acb,"zeta_zero",reference), patch.object(acb,"zeta_zeros",side_effect=AssertionError):
        overlap = run_path(str(ROOT/"ch39-selected-overlap-dirac-singular-gap.py"))
    with patch.object(acb,"zeta_zero",side_effect=AssertionError), patch.object(acb,"zeta_zeros",side_effect=AssertionError):
        verify(overlap)
