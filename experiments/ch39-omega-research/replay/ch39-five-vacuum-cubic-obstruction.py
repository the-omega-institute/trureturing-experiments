"""完整相对弧作用与共用正动量权重下，一项三次裸势无法同时稳定五个匹配根。"""
from pathlib import Path
from runpy import run_path

from flint import arb

pair = run_path(str(Path(__file__).with_name("ch39-common-quadratic-vacuum.py")))
q = pair["q"]


def verify():
    heights = (1342,36,1138,1649,236)
    rows = pair["matched_rows"](heights,refine=True)
    width = rows[-1][0]-rows[0][0]
    assert width > 0
    z = [(w-rows[0][0])/width for w,_ in rows]
    z[0],z[-1] = arb(0),arb(1)
    assert all(a<b for a,b in zip(z,z[1:]))
    # 用第 0、2、4 个高度插值 V'，用另两处的驻点约束消去这两个余量。
    multiplier = {1:q("-18.8"),3:q("-12.33")}
    force = [-multiplier.get(i,arb(0)) for i in range(5)]
    slope = [-width/4,arb(0),arb(0),arb(0),-3*width/4]
    for i in (0,2,4):
        a,b = [z[k] for k in (0,2,4) if k!=i]
        denominator = (z[i]-a)*(z[i]-b)
        derivative = (-(a+b)+3*(2-a-b))/(4*denominator)
        force[i] = derivative+sum(l*(z[k]-a)*(z[k]-b)/denominator for k,l in multiplier.items())
    terms = []
    for i,(_,parts) in enumerate(rows):
        for ref,cur,floor,trace_sum,scale,dim,b,db in parts:
            A = force[i]*b+slope[i]*(db-2*b*b)
            B = -2*slope[i]*b*b
            terms.append((ref,cur,floor,trace_sum,scale,dim*A/scale,dim*B/scale))
    covered = pair["negative_on_window"](terms)
    print("五处均驻定时，第1342与236枚总曲率的1:3加权和为负，动量闭区间数",covered,flush=True)


if __name__ == "__main__":
    verify()
