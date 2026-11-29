"""较重端局部混合一个额外正质量模，同时放置最低层窗与高质量窗的根。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

local = run_path(str(Path(__file__).with_name("ch39-local-color-gap-source.py")))
native, six = local["native"], local["six"]


def verify():
    native["refresh_geometry"]()
    small = six["grids"](37257,(632,804))
    large = six["grids"](78597,(632,724,804))
    data = {(g,h):six["spectrum"](g[0],h,g[1]) for g,h in product(small+large,(35,36))}
    means = {g:(sum(v.log() for v in data[g,35][:9])/9).exp() for g in small+large}
    matrices = {g:local["normalized"](g[0],36,g[1]) for g in small+large}
    losses, detunings, relative, first_order = [], [], [], []
    for a,b in product(small,large):
        c = means[b]/means[a]
        va,vb = c*data[a,36][0],data[b,36][0]
        if va < vb:
            g,scale,light,heavy = b,arb(1),va,vb
        else:
            assert vb < va
            g,scale,light,heavy = a,c,vb,va
        matrix = scale*matrices[g]
        pencil = acb_mat(matrix)
        for i in range(pencil.nrows()):
            pencil[i,i] -= light
        value = pencil.inv()[0,0]
        assert value.imag.contains(0) and value.real > 0
        alpha = 1/value.real
        thresholds = [local["site_source"](matrices[g],scale,v)[0] for v in (16,160000)]
        assert all(t > 0 for t in thresholds)
        ninth = scale*data[g,36][8]
        assert light < heavy < ninth < 16
        losses.append(alpha)
        detunings.append(alpha*(16-light)/(16-ninth))
        relative.append(alpha/(alpha+thresholds[0]))
        first_order.append(heavy.sqrt()-light.sqrt())
        # 两根同属一个矩阵。检验一个内点，连续矩形的覆盖由 Schur 补恒等式保证。
        low = (light+heavy)/2
        high = arb(1024)
        for i in range(pencil.nrows()):
            pencil[i,i] -= low-light
        green_low = pencil.inv()[0,0].real
        green_high = -1/local["site_source"](matrices[g],scale,high)[0]
        mixing_squared = (high-low)/(green_low-green_high)
        bare = low+mixing_squared*green_low
        assert green_low > 0 and green_high < 0 and mixing_squared > 0
        assert low < bare < high and (bare-high-mixing_squared*green_high).contains(0)
    assert len(losses)==32 and all(arb("5.8045e-7") < x < arb("6.1073e-5") for x in losses)
    assert max(detunings) < arb(".00015544") and max(relative) < arb("5.261e-6")
    assert min(first_order) > arb("3.0652e-8")
    for label,vals in (("单站负平方质量项至轻端所需强度",losses),
                       ("额外模的裸平方质量与目标高层的偏离上界",detunings),
                       ("相对两目标间距的偏离上界",relative),
                       ("无限制一阶质量矩阵改动所需的范数",first_order)):
        print(label,min(v.lower() for v in vals).str(12),max(v.upper() for v in vals).str(12))


if __name__ == "__main__":
    verify()
