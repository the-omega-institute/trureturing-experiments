"""六处相对标量泡图的吸收谱符号与恢复匹配窗非负性的参考塔权重。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

ball = run_path(str(Path(__file__).with_name("ch39-four-ball-six-vacuum.py")))
pair, q = ball["pair"], ball["q"]


def absorption(modes,sigma):
    if sigma.is_zero():
        return arb(0)
    total = arb(0)
    for x,weight in modes:
        speed_sq = 1-4*x/sigma
        low,high = max(arb(0),speed_sq.lower()),max(arb(0),speed_sq.upper())
        total += weight*low.sqrt().union(high.sqrt())
    return total


def dispersion_slope(modes):
    # 把有限窗中的虚部除以 πσ² 积分；单模可在阈值起解析积分。
    slope = arb(0)
    for x,weight in modes:
        speed_sq = 1-4*x/1024
        if speed_sq>0:
            slope += weight*speed_sq*speed_sq.sqrt()/(6*arb.pi()*x)
        else:
            assert speed_sq<0
    return slope


def ultraviolet_bound(model, parts):
    length = sum((model["rho"]*model["theta"](d)).sqrt() for _,_,d,_ in model["edges"])
    edges = len(model["edges"])
    assert edges==135 and len(model["V"])==19
    leading = sum(dim*b*b/scale.sqrt() for _,_,_,_,scale,dim,b,_ in parts)*length/(8192*arb.pi())
    variation = sum(dim*b*b for _,_,_,_,_,dim,b,_ in parts)/(100*arb.pi()*arb(5).sqrt())
    # 单塔计数相对 Weyl 主项误差至多为边数，同一模型两高度的计数差至多为站数。
    assert (1-q(".010007"))*leading*q("5e8").sqrt()>2*edges*variation
    return leading


def verify():
    heights = (1342,36,1138,1649,2183,236)
    rows = pair["matched_rows"](heights,refine=True,radius_text="1e-12")
    charged = pair["charged"]
    model = charged["equal"]["shell"]()[0]
    moments = []
    for h,(_,parts) in zip(heights,rows):
        leading = ultraviolet_bound(model,parts)
        towers = []
        for n in (h,35):
            modes = []
            phases = model["phases"](acb.zeta_zero(n).imag)
            for charge,(_,_,_,_,scale,dim,b,_) in zip((-4,6,2),parts):
                logs = charged["arc"]["light_levels"](model,phases,charge=charge,scan=(0,16),
                          heavy_bound=arb(100000),radius_text="1e-12")
                assert 4*scale*100000>1024
                for eigenvalue in logs:
                    x = scale*eigenvalue
                    modes.append((x,dim*b*b*x*x/(8*arb.pi())))
            towers.append(modes)
        target,ref = towers
        moments.append((dispersion_slope(target),dispersion_slope(ref)))
        assert absorption(target,q(".99"))-absorption(ref,q("1.01"))>0
        assert absorption(target,q("36.05"))-absorption(ref,q("35.95")) < -100
        if h==2183:
            # 第 10 项是当前 E 的第一模；在开启边界处用区间包围其值。
            cusp = 4*target[9][0]
            assert 12<cusp<13 and absorption(target,cusp)<q(".010007")*absorption(ref,cusp)
        pending = [(arb(0),arb(1024))]
        count = 0
        while pending:
            left,right = pending.pop()
            # 每座正塔的吸收强度均非减；这一步也覆盖越过开启边界的区间。
            if absorption(target,left)>=q(".010004")*absorption(ref,right):
                count += 1
                continue
            assert right-left>q("1e-10"), (h,left,right)
            mid = (left+right)/2
            pending.extend(((left,mid),(mid,right)))
        print(h,"完整类时窗所需的目标与参考吸收比下界 0.010004，区间数",count,
              "无衰减单塔的高能首项系数",leading.str(6),flush=True)
    forces = [ball["radial_force_and_slope"](parts)[0] for _,parts in rows]
    # 加共同非负线性项及少量参考扣除均使末首比减小，最优端点在完全恢复参考处。
    t0,r0 = moments[0]
    t5,r5 = moments[-1]
    assert r0*t5-r5*t0<0
    assert (t5-t0)-q(".010007")*abs(r5-r0)>0
    values = [t/a**2 for (t,_),a in zip(moments,forces)]
    assert all(a>b for a,b in zip(values,values[1:]))
    best = (values[0]-values[-1])/(values[0]+values[-1])
    assert q(".72745")<best<q(".72747")
    # 若用各高度额外正谱补足差额，首点最低限度已经固定了共用比例的下限。
    min_ratio = (forces[-1]/forces[0])**2
    lower_extra = min_ratio*t0-t5-q(".010007")*abs(min_ratio*r0-r5)
    assert lower_extra>275
    print("有限吸收窗色散补全的最优平方谱力误差约 72.746%；第236枚至少还需 275 个斜率单位",flush=True)


if __name__=="__main__":
    verify()
