"""逐荷连续弧的独立高斯模 Fisher 动能与六个真实匹配根的谱力。"""
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_poly

ball = run_path(str(Path(__file__).with_name("ch39-four-ball-six-vacuum.py")))
pair, q = ball["pair"], ball["q"]


def positive_on_ray(polynomial):
    # s=t/(1-t)。消去正分母后，幂系数除以二项式即为 Bernstein 系数。
    from math import comb
    n = polynomial.degree()
    pending = [([polynomial[i]/comb(n,i) for i in range(n+1)],0)]
    while pending:
        coeff, depth = pending.pop()
        if all(v>0 for v in coeff):
            continue
        assert depth<16 and coeff[0]>0 and coeff[-1]>0
        left,right = [coeff[0]],[coeff[-1]]
        while len(coeff)>1:
            coeff = [(a+b)/2 for a,b in zip(coeff,coeff[1:])]
            left.append(coeff[0])
            right.append(coeff[-1])
        pending.extend(((left,depth+1),(right[::-1],depth+1)))


def verify():
    heights = (1342,36,1138,1649,2183,236)
    rows = pair["matched_rows"](heights,refine=True)
    forces = [ball["radial_force_and_slope"](parts)[0] for _,parts in rows]
    charged = pair["charged"]
    model = charged["equal"]["shell"]()[0]
    signed = [q(t)-q(".014") for t in ("1","-.21","-1","-1","1",".21")]
    for index,charge in enumerate((-4,6,2)):
        # parts 中三个物种的顺序为 U、E、D，Q 和 L 的质量不随 w 变化。
        scales = [parts[index][4] for _,parts in rows]
        factors = [(parts[index][6]/a)**2 for (_,parts),a in zip(rows,forces)]
        levels = []
        for h in (*heights,35):
            phase = model["phases"](acb.zeta_zero(h).imag)
            levels.append(charged["arc"]["light_levels"](model,phase,charge=charge,
                          scan=(0,16),heavy_bound=arb(100000)))
        for use_reference in (False,True):
            for rank in range(9):
                x = [scale*levels[6 if use_reference else i][rank] for i,scale in enumerate(scales)]
                denominators = [arb_poly([v,1])**2 for v in x]
                polynomial = sum(sign*factor*v**2*prod(d for j,d in enumerate(denominators) if i!=j)
                                 for i,(sign,factor,v) in enumerate(zip(signed,factors,x)))
                positive_on_ray(polynomial)
        tail = arb(0)
        for sign,factor,scale in zip(signed,factors,scales):
            # 从第十个连续本征值起均超过 100000，对整个 s≤1024 同时估计。
            lower = (1+1024/(100000*scale))**-2
            tail += sign*factor*(lower if sign>0 else 1)
        assert tail>0
    discrepancy = q(".084")/sum(abs(k) for k in signed)
    assert discrepancy>q(".019")
    print("对任意共用逐模正权重，六点中至少一处 Fisher 动能的平方谱力相对误差超过 1.90%",flush=True)


if __name__=="__main__":
    verify()
