"""第 12182 枚的十九站行列式与枢轴共同纤维中，认证另一组双相位的正汤川强度。"""
import csv
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb, arb_mat, ctx

ROOT = Path(__file__).resolve().parent
def load(name):
    return run_path(str(ROOT/name))

local = load("ch39-shell-threshold-pivot-local-clock-inverse.py")
shell = local["shell"]
grid = load("ch39-holdout64-finite-prime-dyadic-ground.py")
geom = load("ch39-first-ten-smooth-fermion-higgs-control.py")
wilson = load("ch39-yukawa-source-holdout16-reveal.py")["certificate"]
weight = load("ch39-first-nine-gw-yukawa-projection.py")["weight"]


def readouts(x,y):
    matrix = shell["matrix"](0,{724:acb(0,x).exp(),804:acb(0,y).exp()})
    det = matrix.det()
    inv = matrix.inv()[0,0]
    assert det.imag.contains(0) and inv.imag.contains(0) and det.real>0 and inv.real>0
    return arb_mat([[det.real.log()],[1/inv.real]])


def other_phase(target):
    x = arb_mat([[arb("3.03371546")],[arb("2.35454600")]])
    for _ in range(4):
        correction = local["jacobian"](x[0,0],x[1,0]).solve(readouts(x[0,0],x[1,0])-target)
        x = arb_mat([[(x[i,0]-correction[i,0]).mid()] for i in range(2)])
    center = (x[0,0],x[1,0])
    radius = arb("1e-33")
    box = [u+arb(0,radius) for u in center]
    pre = local["jacobian"](*center).inv()
    pre = arb_mat([[pre[i,j].mid() for j in range(2)] for i in range(2)])
    assert not pre.det().contains(0)
    defect = local["norm_max"](arb_mat([[1,0],[0,1]])-pre*local["jacobian"](*box))
    residual = local["norm_max"](pre*(readouts(*center)-target))
    assert defect<arb("1e-24") and residual<arb("1e-39")
    assert residual+defect*radius<radius
    return box,defect,residual


def matter(box):
    # 令 t=1，独立的两个角直接作五链的输入。矩阵元和全格残差保留完整相位盒。
    modes = [(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
             if k<=tuple(-j%13 for j in k)]
    trig = [(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    one = Fraction(1)
    label,h,hgap,margin,_ = grid["certify"](one,one,*box,trig,modes)
    assert label!="zero" and len(modes)==14281
    source = geom["scan"]["source"]
    native = source["ground"]["regge"]["native"]
    with patch.dict(native,{"a":box[0],"b":box[1]}):
        # 所有参数的不确定性已进入 boxed rates；这里的独立高度 t 固定。
        f,fgap,wgap = wilson(arb(1),arb(0),modes,geom["approximate_lowest"],source,arb(0))
        j = arb(0)
        if h==f:
            values=[]
            for k in (h,tuple(-z%13 for z in h)):
                b,m,_=weight(k,arb(1),source)
                assert b>0 and m>0
                values.append(b*m)
            assert values[0].overlaps(values[1])
            j=(values[0]+values[1])/2
    return h,f,j,(hgap,fgap,wgap)


def verify():
    ctx.prec=288
    file=ROOT/"ch39-yukawa-strength-holdout16-results.tsv"
    assert sha256(file.read_bytes()).hexdigest()=="ee89a141ba60bd45ab482a531a8e6553846f8bd73cef9038f1cd2e75ebececcf"
    with file.open() as stream:
        row=next(r for r in csv.DictReader(stream,delimiter="\t") if r["index"]=="12182")
    lo,hi=[grid["real"](Fraction(row[k])) for k in ("height_lo","height_hi")]
    t=lo.union(hi)
    angles=[]
    for key in ("a","b"):
        v=shell[key]*t
        turns=(v/(2*arb.pi())).floor().unique_fmpz()
        assert turns is not None
        angles.append(v-2*turns*arb.pi())
    target=readouts(*angles)
    box,q,r=other_phase(target)
    assert all(0<u<2*arb.pi() for u in angles+box)
    assert all(abs(x-y)>arb(".2") for x,y in zip(angles,box))
    print("原相位、同纤维另一相位、Krawczyk 缺陷与中心残差",
          [v.str(24) for v in angles],[v.str(24) for v in box],q.str(9),r.str(9),flush=True)
    print("D、相对无钟对数阈值、p0",target[0,0].str(18),
          (target[0,0]-shell["logdet"](0,{})).str(18),target[1,0].str(18),flush=True)
    original=matter(angles)
    partner= matter(box)
    assert original[0]!=original[1] and original[2].is_zero()
    assert partner[0]==partner[1] and arb(".9640225036")<partner[2]<arb(".9640225039")
    for tag,(h,f,j,gaps) in zip(("真实零点相位","连续环面同纤维相位"),(original,partner)):
        print(tag,h,f,j.str(20),[v.str(8) for v in gaps],flush=True)


if __name__=="__main__":
    verify()
