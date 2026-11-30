"""用三个十九站读数的绝对容差，在全环面和整个 13^4 格上认证 12177 的正投影。"""
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
inverse = run_path(str(ROOT/"ch39-global-12182-three-readout-zero-strength.py"))
atlas = inverse["global_inverse"]["atlas"]
fiber = inverse["density"]["fiber"]
residual_blocks = run_path(str(ROOT/"ch39-yukawa-source-holdout16-reveal.py"))["residual_blocks"]


def compatible_angles():
    model, schur, _ = atlas["equal"]["shell"]()
    ctx.prec = 288
    shell = fiber["shell"]
    assert model["matrix"].__code__ == shell["matrix"].__code__ and model["sites"] == shell["sites"]
    assert Counter((d, j < 9) for _, j, d, _ in shell["edges"] if d in (724,804)) == {
        (724,True):6, (804,True):6}
    for e, f in zip(model["edges"], shell["edges"], strict=True):
        assert e[:3] == f[:3] and (e[3]-f[3]).contains(0) and abs(e[3]-f[3]) < arb("1e-45")
    height = acb.zeta_zero(12177).imag
    actual = model["phases"](height)
    angles = []
    for d, rate in zip((724,804), ("a","b")):
        phase = shell[rate]*height
        turns = (phase/(2*arb.pi())).floor().unique_fmpz()
        assert turns is not None
        t = phase-2*turns*arb.pi()
        assert (actual[d]-acb(0,t).exp()).contains(0) and 0 < t < 2*arb.pi()
        angles.append(t)

    full = model["matrix"](0,actual)
    inv_full, inv_schur = full.inv(), schur(actual).inv()
    pivots = []
    for i in (0,1):
        assert (inv_full[i,i]-inv_schur[i,i]).contains(0)
        pivots.append(1/inv_full[i,i].real)
    eps, tolerance = arb("1e-8"), arb("1.01e-8")
    assert eps.expm1() < tolerance and all(eps.exp()*eps/(p-eps) < tolerance for p in pivots)
    functions = atlas["fourier"](schur,actual,sites=(0,1))
    center = [v.mid() for v in angles]
    offset = max(abs(v-c).upper() for v,c in zip(angles,center))
    xy = [c/arb.pi() for c in center]
    wide = arb(1)/32768
    assert all(wide < u < 2-wide for u in xy)
    counts = atlas["cover"](functions,[xy],wide,tolerance)
    assert counts["root"] > 0 and counts["root"]+counts["separated"] == 1+3*counts["subdivided"]
    print("全环面叶格", dict(counts), flush=True)
    old = (wide*arb.pi()+offset).upper()
    for subdivisions in (4,1):
        r, _ = inverse["shrink"](center,old,subdivisions)
        # shrink 给出到真实相位的距离。下次雅可比盒以二进中心表示。
        old = (r+offset).upper()
    assert r < arb("3.32176e-7")
    return angles, r


def projection_error(k, angles, radius, source, terms, trig):
    indices = (*k,-sum(k)%13)
    hermitian = terms[0]
    for row, j in zip(terms[1],indices):
        hermitian = hermitian+row[j]+source["adj"](row[j])
    _, _, kernel_gap = residual_blocks(hermitian,source)
    kernel_motion = 16*radius
    block_motion = 2*kernel_motion/(kernel_gap-kernel_motion)
    color, magnitude, gap = fiber["weight"](k,arb(1),source)
    assert kernel_gap > 2 and 2*block_motion < gap and 0 < color < 1
    # 由 (B-lambda')psi' = -delta B psi' 投影到中心最低线的正交补，
    # 得到两条简单最低线的夹角正弦不超过 e/(gap-e)。
    line_distance = block_motion/(gap-block_motion)
    words = list(fiber["grid"]["words"](arb(1),*angles))
    axis = [sum(w[i]*trig[j][0] for w,j in zip(words,indices)) for i in (1,2,3)]
    color_gap = 2*sum(t*t for t in axis).sqrt()
    score_motion = 8*radius
    assert 2*score_motion < color_gap and 0 < magnitude < 1-score_motion
    color_distance = score_motion/(color_gap-score_motion)
    # sqrt(1-color)=||(1-C)psi||。调齐相位后 ||psi'-psi|| <= sqrt(2) sin(angle)。
    delta = arb(2).sqrt()*line_distance+color_distance
    prob_error = delta*(2*(1-color).sqrt()+delta)
    error = score_motion+magnitude*prob_error
    return color*magnitude, error, kernel_gap, gap


def verify():
    angles, radius = compatible_angles()
    modes = [(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
             if k <= tuple(-v%13 for v in k)]
    assert len(modes) == 14281
    box = [t+arb(0,radius.upper()) for t in angles]
    trig = [(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    one = Fraction(1)
    label, h, hgap, margin, _ = fiber["grid"]["certify"](one,one,*box,trig,modes)
    assert label != "zero" and h == (4,2,8,11) and hgap > arb(".02409") and margin > arb(".58323")
    source = fiber["geom"]["scan"]["source"]
    native = source["ground"]["regge"]["native"]
    with patch.dict(native,dict(zip(("a","b"),angles))):
        f, fgap, wgap = fiber["wilson"](arb(1),radius,modes,
                                         fiber["geom"]["approximate_lowest"],source,arb(16))
        assert f == h and fgap > 0 and wgap > 16*radius
        terms = source["noncommuting_terms"](arb(1))
        values = [projection_error(k,angles,radius,source,terms,trig)
                  for k in (h,tuple(-v%13 for v in h))]
    amplitude = sum(v[0] for v in values)/2
    error = sum(v[1] for v in values)/2
    total = amplitude+arb(0,error.upper())
    assert arb(".5828625113") < amplitude < arb(".5828625114")
    assert arb(".58280585") < total < arb(".58291917")
    assert error < arb(".000056652") and abs(total-arb(".5828625113")) < arb(".000056652")
    print("相位半径、全格希格斯/费米支间隔、全格 Wilson 核隙", radius.str(12),
          hgap.str(12), fgap.str(12), wgap.str(12))
    print("胜出纤维的 Wilson 核隙、最低线谱隙", values[0][2].str(12), values[0][3].str(12))
    print("真实 J、统一绝对变化上界、相容 J 下界和上界", amplitude.str(16), error.upper().str(12),
          total.lower().str(12),total.upper().str(12))


if __name__ == "__main__":
    verify()
