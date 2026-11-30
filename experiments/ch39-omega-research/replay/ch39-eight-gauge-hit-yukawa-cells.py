"""检验千枚零点窗内全部八个规范交点的双钟格是否同时开启单态汤川投影。"""
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
fiber = run_path(str(ROOT/"ch39-two-readout-fiber.py"))
phase_cells = run_path(str(ROOT/"ch39-finite-phase-label-gauge.py"))
residual_blocks = run_path(str(ROOT/"ch39-yukawa-source-holdout16-reveal.py"))["residual_blocks"]
src = fiber["geom"]["scan"]["source"]


def kernel_at(k, terms):
    matrix, table = terms
    for row,i in zip(table,(*k,-sum(k)%13)):
        hop = row[i]
        matrix = matrix + hop + src["adj"](hop)
    return matrix


def local_strength(k, fields, magnitude, motion, terms, trig):
    mat = kernel_at(k,terms)
    _, _, kernel_gap = residual_blocks(mat,src)
    assert kernel_gap > motion
    sign_loss = motion / (kernel_gap-motion)
    block_loss = 2*sign_loss
    block = src["at_fiber"](k,terms)[0]
    levels = sorted((z.real for z in block.eig(multiple=True)), key=lambda x:float(x.mid()))
    assert all(u<v for u,v in zip(levels,levels[1:]))
    # 在整格只要有任一最低线成立，就可从范数控制其色方向。
    eye = src["eye"](4)
    if not any(k):
        # k=0 时希格斯色块是标量矩阵，d_H=2。
        assert levels[1]-levels[0] > 2*block_loss
        return magnitude/2, levels[0].sqrt()+sign_loss
    ids = (*k,-sum(k)%13)
    vector = [sum(q[i]*trig[j][0] for q,j in zip(fields,ids)) for i in (1,2,3)]
    x,y,z = vector
    rad = (x*x+y*y+z*z).sqrt()
    color = (src["eye"](2)-acb_mat([[z,acb(x,-y)],[acb(x,y),-z]])/rad)/2
    missed = eye-src["kron"](src["eye"](2),color)
    cluster = acb_mat(4,4)
    for i in (0,1):
        p = eye
        for j in range(4):
            if j != i:
                p = p*(block-levels[j]*eye)/(levels[i]-levels[j])
        cluster += p
    gap = levels[2]-levels[0]
    score_loss = motion/2
    assert gap > block_loss and rad > score_loss
    leakage = (cluster*missed).trace()
    assert leakage.imag.contains(0) and leakage.real < 1
    outside = block_loss/(gap-block_loss)
    color_loss = score_loss/(2*rad-score_loss)
    missed_norm = leakage.real.nonnegative_part().sqrt()+outside+color_loss
    assert missed_norm < 1
    return magnitude*(1-missed_norm**2),levels[0].sqrt()+sign_loss


def verify_cell(index, modes, trig):
    model = fiber["shell"]
    height = phase_cells["prime"]["bracket"](index)
    code = phase_cells["encode"](model,height)
    radius = arb.pi()/2**24
    center = [(2*int(z)+1)*radius for z in code]
    box = [c+arb(0,radius.upper()) for c in center]
    one = Fraction(1)
    label,h,hgap,margin,_ = fiber["grid"]["certify"](one,one,*box,trig,modes)
    assert label != "zero" and margin > 0 and hgap > 0
    fields = list(fiber["grid"]["words"](arb(1),*center))
    src_native = src["ground"]["regge"]["native"]
    with patch.dict(src_native,dict(zip(("a","b"),center))):
        terms = src["noncommuting_terms"](arb(1))
        bounds = [local_strength(k,fields,margin,16*radius,terms,trig)
                  for k in sorted({h,tuple(-v%13 for v in h)})]
        low = min(x.lower() for x,_ in bounds)
        limit = max(v.upper() for _,v in bounds)+arb("1e-8")
        for k,_ in modes:
            if k==h:
                continue
            block_pair,error,gap = residual_blocks(kernel_at(k,terms),src)
            motion = 16*radius
            assert gap > motion
            floor = ((limit+motion/(gap-motion))**2+error).sqrt()
            assert all(src["positive"](p,floor) for p in block_pair)
    print(index,code,h,"全角格 J 下界",low.str(12), flush=True)
    return low


def verify():
    ctx.prec = 256
    modes = [(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
             if k<=tuple(-i%13 for i in k)]
    assert len(modes)==14281
    trig = [(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    ids = sorted(phase_cells["expected"])
    assert ids == [12071,12207,12409,12473,12546,12675,12748,12813]
    with patch.object(acb,"zeta_zero",side_effect=AssertionError), patch.object(acb,"zeta_zeros",side_effect=AssertionError):
        values = [verify_cell(n,modes,trig) for n in ids]
    assert min(values)>arb(".4926003")
    print("八个整格共同严格下界", min(values).str(12))


if __name__ == "__main__":
    verify()
