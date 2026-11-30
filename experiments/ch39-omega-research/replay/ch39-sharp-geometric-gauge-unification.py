"""原壳轻层质量几何平均给出尖阈值三规范相等的两组公共附加质量。"""
from pathlib import Path
from runpy import run_path

from flint import arb

source = run_path(str(Path(__file__).with_name("ch39-gravity-across-zero-heights.py")))
six = source["six"]


def verify():
    positions, refs, targets = source["geometry"]()
    grids = six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    couplings=[arb(".467453"),arb(".63811"),arb("1.0583")]
    slopes=[arb(41)/10,-arb(19)/6,arb(-7)]
    base=[8*arb.pi()**2/g**2-b*arb("26.87") for g,b in zip(couplings,slopes)]
    scalar=[arb(2)/15,arb(2)/3,arb(1)/3]
    extra=[arb(312)/5,arb(0),arb(39)]
    total=[117*d+k for d,k in zip(scalar,extra)]
    assert all((c-78).contains(0) for c in total)
    ratios=[(-(base[j]-base[1])/extra[j]).exp() for j in (0,2)]
    values=[]
    new_masses=[[],[]]
    for b in range(4,12):
        sz,far=grids[b]
        baseline=six["spectrum"](sz,35,far)
        unit=(sum(z.log() for z in baseline[:9])/9).exp()
        masses=[(unit/x).sqrt()/32 for x in positions]
        def nine(row):
            ordered=sorted((masses[i] for i in row),key=lambda x:x.mid())
            assert ordered[0] > (-arb("26.87")).exp() and ordered[8]<1 and ordered[9]>1
            return sum(m.log() for m in ordered[:9])
        fixed=[nine(r) for r in refs]
        for rows in targets.values():
            live=sum(nine(r) for r in rows)
            for g in [0,1,2,3,b]:
                exposure=-live-fixed[g]
                mean=(-exposure/117).exp()
                m1,m3=(ratio*mean for ratio in ratios)
                for record,m in zip(new_masses,(m1,m3)):
                    assert (-arb("26.87")).exp()<m and m<1
                    record.append(m)
                unified=(base[1]-scalar[1]*exposure)/(2*arb.pi())
                for j,m in ((0,m1),(2,m3)):
                    res=(base[j]-scalar[j]*exposure+extra[j]*m.log())/(2*arb.pi())-unified
                    assert res.contains(0) and abs(res) < arb("1e-80")
                values.append(unified)
    print("两组质量除以117层几何均值、质量比",*(r.str(13) for r in ratios),
          (ratios[0]/ratios[1]).str(13))
    print("两种质量除以匹配尺度的范围",[(min(r).str(11),max(r).str(11)) for r in new_masses])
    print("相等处的逆耦合范围",min(values).str(11),max(values).str(11))
    assert min(values)>arb("10.55") and max(values)<arb("10.71")


if __name__=="__main__":
    verify()
