"""在连续双角环面的两个闭方盒，严格排除高能规范交点伴随 J=0 的反例。"""
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb

ROOT = Path(__file__).resolve().parent
square = run_path(str(ROOT/"ch39-actual-clock-square-roots.py"))
project = run_path(str(ROOT/"ch39-three-readout-abstention-retrospective.py"))
fiber = run_path(str(ROOT/"ch39-two-readout-fiber.py"))
projector_motion = run_path(str(ROOT/"ch39-two-readout-zero-density.py"))["projector_motion"]


def gauge(model, reference, center, radius, has_root):
    phase = {d:acb(0,t).exp() for d,t in zip((724,804),center)}
    tables = square["tables_for"](model,reference,phase,radius)
    box = square["root_region"](tables) if has_root else None
    excluded, contained = square["decade"]["classify"](tables,box)
    assert bool(contained) == has_root
    if box:
        w, logs = box
        scale = 1000*logs.exp()
        assert arb("-.437") < w < arb("-.434") and arb("2.8e15") < scale < arb("3e15")
        print("规范唯一根，w 与能标 GeV",w.lower().str(12),w.upper().str(12),
              scale.lower().str(12),scale.upper().str(12))
    else:
        print("规范全窗的排除盒数、含根盒数",excluded,contained)


def spin_gap(k, terms, src):
    indices = (*k,-sum(k)%13)
    kernel = project["kernel"](terms,indices,src)
    return project["residual_blocks"](kernel,src)[2]


def matter(center,radius,modes,trig,should_open):
    box = [a+arb(0,radius.upper()) for a in center]
    one = Fraction(1)
    scalar = fiber["grid"]["certify"]
    label, h, hgap, margin, _ = scalar(one,one,*box,trig,modes)
    assert label != "zero" and margin > arb(".9")
    src = fiber["geom"]["scan"]["source"]
    t = arb(1)
    move = 16*radius
    with patch.dict(src["ground"]["regge"]["native"],dict(zip(("a","b"),center))):
        terms = src["noncommuting_terms"](t)
        if should_open:
            f,fgap,_ = fiber["wilson"](t,radius,modes,fiber["geom"]["approximate_lowest"],src,arb(16))
            assert f == h == (6,0,7,0) and fgap > arb(".02")
            _,_,_,_,color_gap = scalar(one,one,*center,trig,modes)
            color_loss = projector_motion(8*radius,color_gap/2)
            vals = []
            for k in (h,tuple(-i%13 for i in h)):
                g = spin_gap(k,terms,src)
                assert move < g
                block_loss = 2*move/(g-move)
                overlap, weight, line_gap = fiber["weight"](k,t,src)
                prob = overlap-2*projector_motion(block_loss,line_gap)-color_loss
                assert prob > 0 and weight > 8*radius
                vals.append(prob*(weight-8*radius))
            lower = (sum(vals)/2).lower()
            assert lower > arb(".1")
            print("两种最低动量、各自竞争间隔、J 下界",h,f,hgap.str(10),fgap.str(10),lower.str(12))
        else:
            assert h == (0,1,0,12) and hgap > arb(".019")
            zero = (0,0,0,0)
            _, upper = src["bracket"](src["at_fiber"](zero,terms))
            upper += move/(spin_gap(zero,terms,src)-move)
            lowers = []
            for k in (h,tuple(-i%13 for i in h)):
                lower, _ = src["bracket"](src["at_fiber"](k,terms))
                g = spin_gap(k,terms,src)
                assert g > move
                lowers.append(lower-move/(g-move))
            lower = min(v.lower() for v in lowers)
            assert upper < arb(".086") and lower > arb(".109") and upper < lower
            print("希格斯最低动量、零动量试态上界、希格斯两纤维下界、J",
                  h,upper.str(12),lower.str(12),0)


def verify():
    model,reference = square["geometry"](acb.zeta_zero(35).imag)
    modes = [(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
             if k <= tuple(-i%13 for i in k)]
    assert len(modes) == 14281
    trig = [(2*arb.pi()*j/13).sin_cos() for j in range(13)]
    for center,radius,hit in (((arb(".21"),arb("-.27")),arb(".001"),False),
                              ((arb.pi()+arb(".04"),arb(".12")),arb(".000001"),True)):
        print("中心和逐坐标半径",[v.str(12) for v in center],radius.str(12),flush=True)
        gauge(model,reference,center,radius,hit)
        matter(center,radius,modes,trig,hit)


if __name__ == "__main__":
    verify()
