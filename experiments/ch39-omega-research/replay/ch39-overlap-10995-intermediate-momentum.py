"""在希格斯交叉点与三个费米等值盒上穷举十三格，认证两种算子之间的换支差异。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb,ctx

root=Path(__file__).resolve().parent
residual=run_path(str(root/"ch39-overlap-higgs-10995-fiber-agreement.py"))
source=residual["source"]
higgs=run_path(str(root/"ch39-thirteen-higgs-first-clock-crossing.py"))
left,right=higgs["LEFT"],higgs["RIGHT"]
middle=(3,4,10,10)


def exact(k,terms):
    return source["bracket"](source["at_fiber"](k,terms))


def scan(center,radius,lowest,others_floor):
    terms=source["noncommuting_terms"](center)
    # Wilson 速度小于8，盒内核隙大于0.008，故每个奇异值的移动小于1000乘半径。
    loss=1000*radius
    assert 8*radius<arb(".001")
    high=max(exact(k,terms)[1] for k in lowest)+loss
    assert high<others_floor-loss
    safe=(others_floor*others_floor+arb("8e-8")).sqrt()
    count=0
    for k in product(range(13),repeat=4):
        if k>tuple(-j%13 for j in k):
            continue
        count+=1
        h=terms[0]
        for row,j in zip(terms[1],(*k,-sum(k)%13)):
            hop=row[j]
            h=h+hop+source["adj"](hop)
        blocks=residual["certified_blocks"](h)
        if k not in lowest:
            assert all(source["positive"](m,safe) for m in blocks)
    assert count==14281
    return high,others_floor-loss


def crossing(center,k1,k2,lowest,others_floor):
    radius=arb(1)/10**7
    for t,one,two in ((center-radius,k1,k2),(center+radius,k2,k1)):
        terms=source["noncommuting_terms"](t)
        assert exact(one,terms)[1]<exact(two,terms)[0]
    high,low=scan(center,radius,lowest,others_floor)
    print("费米两支等值盒中心、半宽、全盒最低候选上界及其余下界",
          center.str(15),radius.str(3),high.str(10),low.str(10),flush=True)


def verify():
    ctx.prec=192
    rates=higgs["regge"]["native"]
    assert 8*(rates["a"]+rates["b"])<8
    scalar_cross=higgs["verify"]()
    ctx.prec=192
    c=arb("10722.17480925671")
    radius=arb("1e-11")
    assert abs(scalar_cross-c)<radius
    terms=source["noncommuting_terms"](c)
    branches=[]
    for k in (left,right,middle):
        lo,hi=exact(k,terms)
        branches.append((lo-radius*1000,hi+radius*1000))
    assert branches[2][1]<branches[1][0] and branches[1][1]<branches[0][0]
    print("希格斯交叉处三条费米奇异值",[(k,u.str(11),v.str(11))
        for k,(u,v) in zip((left,right,middle),branches)],flush=True)
    scan(c,radius,{middle},arb(".1466"))

    witness=arb(1072217)/100
    assert source["ground"]["evaluate"](witness)[0]==left
    high,low=scan(witness,arb(0),{middle},arb(".1459"))
    print("有理高度、希格斯最低对、费米最低对、费米上界与其余下界",
          witness.str(12),left,middle,high.str(12),low.str(12),flush=True)
    crossing(arb("10722.11134711"),left,middle,{left,middle},arb(".1386"))
    crossing(arb("10722.166229716"),left,right,{middle},arb(".1453"))
    crossing(arb("10722.21890338"),middle,right,{middle,right},arb(".1538"))


if __name__=="__main__":
    verify()
