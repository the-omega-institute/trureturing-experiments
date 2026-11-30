"""完整相对标量圈的外动量 Hessian：六个匹配根的首项与有限动量窗符号。"""
from pathlib import Path
from runpy import run_path

from flint import arb

pair = run_path(str(Path(__file__).with_name("ch39-common-quadratic-vacuum.py")))
q = pair["q"]


def verify():
    heights = (1342,36,1138,1649,2183,236)
    rows = pair["matched_rows"](heights,refine=True)
    for h,(_,parts) in zip(heights,rows):
        terms = []
        at_zero,surface = arb(0),arb(0)
        for ref,cur,floor,trace_sum,scale,dim,b,db in parts:
            weight = dim*b*b/scale
            at_zero += weight*(cur(arb(0))-ref(arb(0)))
            terms.append((ref,cur,floor,trace_sum,scale,-weight,arb(0)))
            u = arb(1024)/scale
            f,ufp = pair["narrow_pair"](ref,cur,floor,trace_sum,u.lower(),u.upper(),True)
            surface += weight*(f+ufp)
        boxes = pair["negative_on_window"](terms)
        sixth = at_zero/(3360*arb.pi()**2)
        second_cut = 1024**2*surface/(48*arb.pi()**2)
        assert q(".021")<sixth<q(".035") and second_cut<0
        print(h,"完整相对圈的六阶系数",sixth.str(7),"正迹组合区间数",boxes,
              "平移后截球的二阶系数",second_cut.str(7),flush=True)


if __name__=="__main__":
    verify()
