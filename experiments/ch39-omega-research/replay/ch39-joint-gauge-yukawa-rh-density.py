"""在第 12207 枚的双钟相位附近，给出规范交汇与单态汤川正强度的联合密度下界。"""
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb, ctx

ROOT=Path(__file__).resolve().parent
gauge=run_path(str(ROOT/"ch39-finite-phase-label-gauge.py"))
matter=run_path(str(ROOT/"ch39-eight-gauge-hit-yukawa-cells.py"))
square=gauge["square"]
RADIUS="0.001"


def matter_box(center,radius):
    fiber=matter["fiber"]
    trig=[(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    modes=[(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
           if k<=tuple(-i%13 for i in k)]
    assert len(modes)==14281
    box=[c+arb(0,radius.upper()) for c in center]
    one=Fraction(1)
    label,h,hgap,margin,_=fiber["grid"]["certify"](one,one,*box,trig,modes)
    assert label!="zero" and h==(0,0,0,0)
    src=matter["src"]
    with patch.dict(src["ground"]["regge"]["native"],dict(zip(("a","b"),center))):
        terms=src["noncommuting_terms"](arb(1))
        motion=16*radius
        kernel=matter["kernel_at"](h,terms)
        _,_,gg=matter["residual_blocks"](kernel,src)
        assert gg>motion
        local=src["at_fiber"](h,terms)[0]
        eig=sorted([z.real for z in local.eig(multiple=True)],key=lambda x:float(x.mid()))
        assert eig[0]>=0
        limit=eig[0].sqrt()+motion/(gg-motion)
        for k,_ in modes:
            if k==h:
                continue
            pair,error,gap=matter["residual_blocks"](matter["kernel_at"](k,terms),src)
            assert gap>motion
            floor=((limit+motion/(gap-motion))**2+error).sqrt()
            assert all(src["positive"](block,floor) for block in pair),k
        # 在 k=0 完整希格斯色投影为 I_2。任意非空最低左余域的贡献 >= m/2。
    return hgap,margin/2


def verify():
    ctx.prec=320
    model= matter["fiber"]["shell"]
    raw=gauge["prime"]["bracket"](12207)
    code=gauge["encode"](model,raw)
    assert code==(16491493,154265)
    center=[(2*c+1)*arb.pi()/2**24 for c in code]
    # 坐标对换保持势、弦类与钟边定向，有向 Berry 平行移动取复共轭。
    perm=[model["sites"].index((x,z,y)) for x,y,z in model["sites"]]
    edges={(i,j):(d,g) for i,j,d,g in model["edges"]}
    for (i,j),(d,g) in edges.items():
        x,y=perm[i],perm[j]
        if d in square["keys"]:
            assert x<y
        dd,u=edges[min(x,y),max(x,y)]
        assert dd==d
        oriented=u if x<y else u.conjugate()
        assert abs(oriented-g.conjugate())<arb("1e-40")

    radius=arb(RADIUS)
    hgap,strength=matter_box(center,radius)
    print("希格斯间隙和 J 下界",hgap.str(10),strength.str(10),flush=True)
    model,ref=square["geometry"](gauge["prime"]["bracket"](35))
    # 将大盒均分成 4×4；临近规范窗边界时，继续二分无法一次覆盖的子盒。
    boxes=[]
    def certify_gauge(point,r,depth):
        ph={k:acb(0,v).exp() for k,v in zip(square["keys"],point)}
        tables=square["tables_for"](model,ref,ph,r)
        try:
            root=square["root_region"](tables)
            dropped,contained=gauge["decade"]["classify"](tables,root)
            assert contained>0
        except AssertionError:
            if depth>=3:
                raise
            for i,j in product((-1,1),repeat=2):
                certify_gauge([v+r*k/2 for v,k in zip(point,(i,j))],r/2,depth+1)
            return
        assert arb("1e15")<1000*root[1].exp()<arb("1e16")
        assert arb("-.45")<root[0]<arb("-.4")
        boxes.append((root[0],1000*root[1].exp(),depth))
    for i,j in product((-3,-1,1,3),repeat=2):
        certify_gauge([v+k*radius/4 for v,k in zip(center,(i,j))],radius/4,0)
    assert sum(Fraction(1,16*4**d) for _,_,d in boxes)==1
    print("覆盖叶个数、根的共同 w 与能标上下界",len(boxes),
          min(w.lower() for w,_,_ in boxes).str(12),max(w.upper() for w,_,_ in boxes).str(12),
          min(mu.lower() for _,mu,_ in boxes).str(12),max(mu.upper() for _,mu,_ in boxes).str(12),flush=True)
    assert abs(center[0].sin())>radius and strength>arb(".49196")
    print("两个相反相位方盒的密度",2*(radius/arb.pi())**2,flush=True)


if __name__=="__main__":
    verify()
