"""核验原 1238 编号内齐次反号的全部 32 对十三格自由希格斯基态。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ground = run_path(str(Path(__file__).with_name("ch39-thirteen-regge-ground-clock-control.py")))
regge = ground["regge"]


def verify():
    ctx.prec = 192
    low, count = regge["LOW"], regge["COUNT"]
    assert (low,count)==(10855,1238)
    zeros = acb.zeta_zeros(low,count)
    assert len(zeros)==count and all(z.real == arb(1)/2 for z in zeros)
    assert all(a.imag < b.imag for a,b in zip(zeros,zeros[1:]))
    frequency = regge["native"]["a"]
    rows = []
    for n,z in enumerate(zeros,low):
        heights = z.imag, regge["smooth"](n)
        fixed = [regge["load_slope"]((frequency*h).cos()) for h in heights]
        assert not (fixed[0]*fixed[1]).contains(0)
        if fixed[0]*fixed[1]>0:
            continue
        pair = [ground["evaluate"](h) for h in heights]
        for (_,best,gap,p,slope,control),homogeneous in zip(pair,fixed):
            assert (control-homogeneous).contains(0)
            assert best>arb("4.166") and gap>0 and p>arb(".969") and slope>84
        first,second = pair
        assert not (first[4]-second[4]).contains(0)
        rows.append((n,first,second))
        print("编号、实际与平滑基态导数、最低动量是否相同",n,first[4].str(11),second[4].str(11),
              first[0]==second[0],flush=True)
    assert len(rows)==32
    assert all(first[4]>0 and second[4]>0 for _,first,second in rows)
    sides = [(n,side,row) for n,a,b in rows for side,row in (("实际",a),("平滑",b))]
    for index,field in ((1,"峰值"), (2,"谱隙"), (3,"归一负载"), (4,"形状导数")):
        for label,func in (("最小",min),("最大",max)):
            n,side,row = func(sides,key=lambda value:float(value[2][index].mid()))
            for nn,ss,other in sides:
                if (nn,ss)!=(n,side):
                    if func is min:
                        assert row[index]<other[index]
                    else:
                        assert row[index]>other[index]
            print(label+field,n,side,row[index].str(14),flush=True)
    changed = [n for n,a,b in rows if a[0]!=b[0]]
    differences = [abs(a[4]-b[4]) for _,a,b in rows]
    print("最低动量对改变的编号",changed)
    print("两侧导数差绝对值的最小、最大",min(differences).str(13),max(differences).str(13))
    print("齐次反号、基态反号、基态两侧同正、负载未定义、高阶简并",len(rows),0,len(rows),0,0)


if __name__=="__main__":
    verify()
