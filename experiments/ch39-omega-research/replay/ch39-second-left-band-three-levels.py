"""12546 双钟整格：对全格最低两个不同左奇异值的谱投影，完整正谱恰三档且非等比。"""
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
spin = run_path(str(ROOT/"ch39-eight-gauge-hits-right-spin-spectrum.py"))
cells, src = spin["cells"], spin["src"]
fiber = cells["fiber"]


def project_two(block):
    values = sorted((z.real for z in block.eig()),key=lambda v:v.mid())
    assert all(a < b for a,b in zip(values,values[1:]))
    identity = src["eye"](4)
    selected = acb_mat(4,4)
    for i in (0,1):
        p = identity
        for j in range(4):
            if i != j:
                p = p*(block-values[j]*identity)/(values[i]-values[j])
        selected += p
    assert all(z.contains(0) for z in (selected*selected-selected).entries())
    return values,selected


def color_motion(k,fields,trig,radius):
    indices = (*k,-sum(k)%13)
    axis = [sum(w[i]*trig[j][0] for w,j in zip(fields,indices)) for i in (1,2,3)]
    gap = 2*sum(t*t for t in axis).sqrt()
    e = 8*radius
    assert gap > 2*e
    return e/(gap-e)


def verify():
    ctx.prec = 288
    height = cells["phase_cells"]["prime"]["bracket"](12546)
    code = cells["phase_cells"]["encode"](fiber["shell"],height)
    assert code == (8344948,418741)
    radius = arb.pi()/2**24
    angles = [(2*j+1)*radius for j in code]
    box = [v+arb(0,radius.upper()) for v in angles]
    modes = [(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
             if k <= tuple(-v%13 for v in k)]
    assert len(modes) == 14281
    trig = [(2*arb.pi()*j/13).sin_cos() for j in range(13)]
    grid = fiber["grid"]
    label,k,_,m_lower,_ = grid["certify"](Fraction(1),Fraction(1),*box,trig,modes)
    assert label != "zero" and m_lower > 0 and k == (6,0,7,0)
    pair = (k,tuple(-v%13 for v in k))
    fields = list(grid["words"](arb(1),*angles))
    colors = {h:spin["color_projection"](h,fields,trig) for h in pair}
    err_color = max(color_motion(h,fields,trig,radius).upper() for h in pair)
    responses,errors = {},{}
    with patch.dict(src["ground"]["regge"]["native"],dict(zip(("a","b"),angles))):
        geom = fiber["geom"]
        f,fgap,global_gap = fiber["wilson"](arb(1),radius,modes,geom["approximate_lowest"],src,arb(16))
        assert f == k and fgap > arb(".016")
        terms = src["noncommuting_terms"](arb(1))
        for w in pair:
            kernel = cells["kernel_at"](w,terms)
            _,_,g = cells["residual_blocks"](kernel,src)
            move = 16*radius
            assert global_gap > move and g > move
            delta = 2*move/(g-move)
            levels,p = project_two(src["at_fiber"](w,terms)[0])
            assert levels[1]-levels[0] > 2*delta and levels[2]-levels[1] > 2*delta
            # Weyl gives the second singular value in this fiber; fgap covers all other fibers.
            assert (levels[1]+delta).sqrt()-(levels[0]-delta).sqrt() < fgap
            for h,col in colors.items():
                q = tuple((i-j)%13 for i,j in zip(w,h))
                value = spin["spin_response"](p,col)/2
                responses[q] = responses.get(q,acb_mat(2,2))+value
                # Davis--Kahan for the bottom-two cluster. Compression uses the color isometry.
                dp = delta/(levels[2]-levels[1]-delta)
                err = (dp+2*arb(2).sqrt()*err_color)/2
                errors[q] = errors.get(q,arb(0))+err
        print("两条中心左奇异值，全盒与其余动量的最低奇异值间隔",
              levels[0].sqrt().str(13),levels[1].sqrt().str(13),fgap.str(13))

    zero = (0,0,0,0)
    assert len(responses) == 3 and len(errors) == 3
    eps = acb_mat([[0,1],[-1,0]])
    assert eps*eps.conjugate() == -src["eye"](2)
    for q, block in responses.items():
        neg = tuple(-v%13 for v in q)
        check = responses[neg]-eps*block.conjugate()*src["adj"](eps)
        assert all(z.contains(0) and abs(z) < arb("1e-29") for z in check.entries())
    central = responses[zero].trace().real/2
    assert all(z.contains(0) for z in (responses[zero]-central*src["eye"](2)).entries())
    side = next(q for q in responses if q != zero)
    values = sorted((z.real for z in responses[side].eig()),key=lambda v:v.mid())+[central]
    assert (2*sum(values)-2).contains(0)
    band = [v+arb(0,errors[q].upper()) for v,q in zip(values,(side,side,zero))]
    a,b,c = band
    assert 0 < a < b < c
    ratio = b*b/(a*c)
    assert arb(".03") < ratio < arb(".04")
    center_ratio = values[1]**2/(values[0]*values[2])
    print("三个正平方强度/m，中心值",*[v.str(14) for v in values])
    print("整格三档包围",*[(v.lower().str(10),v.upper().str(10)) for v in band])
    print("中心、全盒的中档平方/首尾乘积",center_ratio.str(14),ratio.lower().str(12),ratio.upper().str(12))
    span = (c.upper()/a.lower()).sqrt().upper()
    mismatch = (arb("1776.8")/(arb(".5111")*span)).sqrt().lower()
    assert span < arb("9.87556") and mismatch > arb("18.76227")
    print("全盒正奇异值跨度上界，同尺度轻子静止质量的最小乘性误差下界",
          span.str(15),mismatch.str(15))
    print("正档重数 2, 2, 2，右手核维数",2*13**4-6)


if __name__ == "__main__":
    verify()
