"""在三千个已分类实际编号上，计算指定素数幂拍频格号分开两类样本的最少位数。"""
from collections import defaultdict
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

phase = run_path(str(Path(__file__).with_name("ch39-actual-clock-square-roots.py")))
hits = {10262,10396,10459,10594,10657,10792,11062,11198,11325,11397,
        11461,11661,11733,11797,11870,11998,12071,12207,12409,12473,
        12546,12675,12748,12813}
bits = 32


def labels(model):
    result = {}
    for n,zero in enumerate(acb.zeta_zeros(10001,3000),10001):
        phases = model["phases"](zero.imag)
        u,v = (phases[k] for k in (724,804))
        chans = (u**8*v**-7,u**9*v**-8,u**-10*v**9)
        row = []
        for z in chans:
            tick = ((1<<bits)*z.arg()/(2*arb.pi())).floor().unique_fmpz()
            assert tick is not None
            row.append(int(tick) % (1<<bits))
        result[n] = row
    return result


def minimum(rows, axes):
    previous = None
    for b in range(bits+1):
        bins = defaultdict(list)
        for n, row in rows.items():
            bins[tuple(row[k]>>(bits-b) for k in axes)].append(n)
        bad = []
        errors = 0
        for code, ns in bins.items():
            pos = [n for n in ns if n in hits]
            neg = [n for n in ns if n not in hits]
            if pos and neg:
                errors += min(len(pos),len(neg))
                bad.append((min(pos),min(neg),code))
        if not bad:
            assert previous
            return b, previous
        previous = (errors, sorted(bad)[0])
    raise ArithmeticError("本精度仍有两类同格")


if __name__ == "__main__":
    ctx.prec = 192
    model, _ = phase["geometry"](acb.zeta_zero(35).imag)
    rows = labels(model)
    for name, axes, expected in (("27",(0,),18),("41",(1,),15),("8/4",(2,),15),
                                 ("27及41",(0,1),9),("8/4及27",(2,0),8)):
        b, (e, witness) = minimum(rows,axes)
        assert b == expected
        print(name,"样本刚可分的每项位数",b,"前一阶至少误判",e,"一对(有根、无根、共同格号)",witness)
