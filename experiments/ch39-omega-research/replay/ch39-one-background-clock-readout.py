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
    outer_and_inner = (0, *inner)
    smaller_rest = [i for i in rest if i != 0]
    smaller_minor = caps["block"](fixed,smaller_rest,smaller_rest).det().real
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
        # 额外三次测量辨认统一但未知的源强。选取几种强度作为实际输入复核。
        for strength in (arb(1)/4, arb(1), arb(7)/3):
            single = {i:ratio((i,),strength)-1 for i in caps["decoder"]["SITES"]}
            third = (ratio(inner,2*strength)-4*ratio(inner,strength)+3+6*single[6])/4
            linear = single[0]+3*single[6]
            reduced = [(ratio(outer_and_inner,k*strength)-1-k*linear)/k**2 for k in (1,2,3)]
            fourth = (reduced[0]-2*reduced[1]+reduced[2])/2
            inferred = fourth*minor/(third*smaller_minor)
            assert inferred > 0 and (inferred-strength).contains(0)
            calibrated_det = inferred**3*minor/(third*heavy_det)
            assert (calibrated_det-s.det().real).contains(0)
            for i,j in caps["decoder"]["PAIRS"]:
                mixed = (1+single[representatives[i]])*(1+single[representatives[j]])
                scaled_power = mixed-ratio((i,j),strength)
                assert (scaled_power/inferred**2-abs(green[i,j])**2).contains(0)


if __name__ == "__main__":
    verify()
