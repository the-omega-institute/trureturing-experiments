"""从同一背景的有限正势响应取回行列式与双钟辨认所需的读数。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

caps = run_path(str(Path(__file__).with_name("ch39-clock-cap-sources.py")))


def verify():
    model, schur, _ = caps["fiber"]["equal"]["shell"]()
    inner = (6,7,8)
    rest = [i for i in range(19) if i not in inner]
    edges = [(i,j) for i,j,d,_ in model["edges"] if d in (724,804)]
    assert all(i < 6 and j in inner for i,j in edges)
    assert all(len({i for i,k in edges if k == j}) == 4 for j in inner)
    fixed = model["matrix"](0,{})
    minor = caps["block"](fixed,rest,rest).det().real
    heavy = list(range(9,19))
    heavy_det = caps["block"](fixed,heavy,heavy).det().real
    inner_det = caps["block"](fixed,inner,inner).det().real
    assert 0 < inner_det < 490 and minor > 0 and heavy_det > 0
    err = arb(11)/(4*10**6)
    assert err/(arb(1)/490-err) < arb(135)/100000
    sites = model["sites"]
    representatives = {}
    for i in caps["decoder"]["SITES"]:
        site = sites[i]
        for k in range(3):
            representatives[sites.index(site[k:]+site[:k])] = i

    for height in range(36,44):
        phase = model["phases"](acb.zeta_zero(height).imag)
        full = model["matrix"](0,phase)
        det = full.det().real
        def ratio(indices, strength):
            loaded = acb_mat(full)
            for j in indices:
                loaded[j,j] += strength
            return loaded.det().real/det

        g = {i:ratio((i,),1)-1 for i in caps["decoder"]["SITES"]}
        cubic = (ratio(inner,2)-4*ratio(inner,1)+3+6*g[6])/4
        assert cubic > arb(1)/490
        recovered = minor/(heavy_det*cubic)
        s = schur(phase)
        assert (recovered-s.det().real).contains(0)
        green = s.inv()
        for i,j in caps["decoder"]["PAIRS"]:
            intensity = (1+g[representatives[i]])*(1+g[representatives[j]])-ratio((i,j),1)
            assert (intensity-abs(green[i,j])**2).contains(0)
        print(height, "三次系数、同一背景重建的九站行列式", cubic.str(15), recovered.str(16))


if __name__ == "__main__":
    verify()
