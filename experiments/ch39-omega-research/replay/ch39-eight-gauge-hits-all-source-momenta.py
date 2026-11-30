"""八个有规范交点的双角格中，枚举单态平面波的全部外源动量及总强度。"""
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
cells = run_path(str(ROOT/"ch39-eight-gauge-hit-yukawa-cells.py"))
src = cells["src"]


def side_fraction(k, terms, fields, trig, radius):
    sign_error = 16*radius
    kernel = cells["kernel_at"](k,terms)
    _, _, kernel_gap = cells["residual_blocks"](kernel,src)
    assert kernel_gap > sign_error
    block_error = 2*sign_error/(kernel_gap-sign_error)
    matrix = src["at_fiber"](k,terms)[0]
    levels = sorted((z.real for z in matrix.eig(multiple=True)),key=lambda v:float(v.mid()))
    assert all(a<b for a,b in zip(levels,levels[1:]))
    assert levels[1]-levels[0] > 2*block_error
    if not any(k):
        return arb(0)
    ids = (*k,-sum(k)%13)
    x,y,z = [sum(row[i]*trig[j][0] for row,j in zip(fields,ids)) for i in (1,2,3)]
    length = (x*x+y*y+z*z).sqrt()
    angular_change = 8*radius
    assert length > angular_change
    color = (src["eye"](2)-acb_mat([[z,acb(x,-y)],[acb(x,y),-z]])/length)/2
    eye = src["eye"](4)
    opposite = eye-src["kron"](src["eye"](2),color)
    cluster = acb_mat(4,4)
    for i in (0,1):
        projector = eye
        for j in range(4):
            if j != i:
                projector = projector*(matrix-levels[j]*eye)/(levels[i]-levels[j])
        cluster += projector
    restricted = cluster*opposite*cluster
    trace = restricted.trace().real
    trace_sq = (restricted*restricted).trace().real
    disc = (2*trace_sq-trace*trace).nonnegative_part().sqrt()
    minimum = ((trace-disc)/2).nonnegative_part()
    maximum = ((trace+disc)/2).nonnegative_part()
    outside = block_error/(levels[2]-levels[0]-block_error)
    color_error = angular_change/(2*length-angular_change)
    lower = minimum.sqrt()*(1-outside**2).sqrt()-outside-color_error
    upper = maximum.sqrt()+outside+color_error
    assert lower>0
    return (lower**2).union(upper**2)


def verify():
    ctx.prec=256
    grid=cells["fiber"]["grid"]
    radius=arb.pi()/2**24
    trig=[(2*arb.pi()*k/13).sin_cos() for k in range(13)]
    modes=[(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4) if k<=tuple(-j%13 for j in k)]
    assert len(modes)==14281
    support=set()
    for n in sorted(cells["phase_cells"]["expected"]):
        h=cells["phase_cells"]["prime"]["bracket"](n)
        code=cells["phase_cells"]["encode"](cells["fiber"]["shell"],h)
        angles=[(2*j+1)*radius for j in code]
        one=Fraction(1)
        label,k,_,_,_=grid["certify"](one,one,*angles,trig,modes)
        assert label!="zero"
        fields=list(grid["words"](arb(1),*angles))
        with patch.dict(src["ground"]["regge"]["native"],dict(zip(("a","b"),angles))):
            terms=src["noncommuting_terms"](arb(1))
            bands=[side_fraction(w,terms,fields,trig,radius) for w in {k,tuple(-i%13 for i in k)}]
        frac=bands[0]
        for band in bands[1:]:
            frac=frac.intersection(band)
        shifts=sorted({tuple(sign*2*i%13 for i in k) for sign in (1,-1)})
        support.update(shifts)
        if any(k):
            assert frac>0 and frac/2 < arb(".0193")
            print(n,shifts,"每个外侧动量占总模方份额",(frac/2).lower().str(9),(frac/2).upper().str(9),flush=True)
        else:
            print(n,"单一零动量",flush=True)
    assert len(support)==9


if __name__=="__main__":
    verify()
