"""用剩余角域自身的四十五个有序轻能级包围两圈规范流。"""
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
area = run_path(str(ROOT / "ch39-joint-gauge-chiral-index-area.py"))
gauge = area["gauge"]
tower = gauge["tower"]
charges = gauge["charges"]


def candidates(size, cells, parameters):
    # 原投影入口用模块常数传递输出网格；限定其作用域后原值自动恢复。
    scope = gauge["area"]["determinant_grid"].__globals__
    with patch.dict(scope, {"N":size}):
        return area["gauge_candidates"](size,cells,parameters)


def spectral_ranges(model, cells, global_bands, divisions=1):
    """在指定细格并集上，逐荷逐级夹住原弧算子的轻能级。"""
    n = 256*divisions
    cells = {(divisions*i+a, divisions*j+b) for i,j in cells
             for a,b in product(range(divisions),repeat=2)}
    phases = [acb(0, (2*i+1)*arb.pi()/n).exp() for i in range(n)]
    bands = {}
    for q in charges:
        fixed, moving = tower["fixed_and_moving"](model, q)
        assert max(sum(a == i for a,b,_,_ in moving) for i in range(6)) == 2
        assert max(sum(b == j for a,b,_,_ in moving) for j in range(6,9)) == 4
        matrix = acb_mat(fixed)
        for a,b,_,_ in moving:
            matrix[a,a] += 1
            matrix[b,b] += 1
        drift = (arb(8).sqrt()*abs(q)*arb.pi()/n).upper()
        lows, highs = [arb(20)]*9, [arb(0)]*9
        for i,j in cells:
            for a,b,axis,u in moving:
                matrix[a,b] = u*phases[(i,j)[axis]]**q
                matrix[b,a] = matrix[a,b].conjugate()
            vals = tower["ordered_eigenvalues"](matrix)
            for k,v in enumerate(vals):
                lows[k] = min(lows[k],v.lower())
                highs[k] = max(highs[k],v.upper())
        bands[q] = [(max(a,((lo-drift-arb(".00007"))/arb("1.001")).lower()),
                     min(b,(hi+drift).upper()))
                    for (a,b),lo,hi in zip(global_bands[q],lows,highs)]
        assert all(0<a<=b for a,b in bands[q])
    return bands


def local_projection(parameters, cells):
    model, global_bands, reference, _, _ = parameters
    bands = spectral_ranges(model, cells, global_bands)
    settings = {"cuts":(arb(0),), "parts":8, "steps":256}
    with patch.dict(gauge["compensated_boxes"].__globals__,settings), patch.dict(gauge,settings):
        constants, weights = gauge["compensated_boxes"](reference,bands)
        return candidates(256, cells, (model,bands,reference,constants,weights))


def fine_projection(parameters, parents):
    """只在最后的相位块及其顶点计算行列式，傅里叶曲率沿用原七阶插值。"""
    model, global_bands, reference, _, _ = parameters
    subdivisions = 2
    bands = spectral_ranges(model, parents, global_bands,4)
    old = gauge["area"]["determinant_grid"]
    n = 256*subdivisions
    cells = {(subdivisions*i+a,subdivisions*j+b) for i,j in parents
             for a,b in product(range(subdivisions),repeat=2)}
    vertices = {(i+a,j+b) for i,j in cells for a,b in product((0,1),repeat=2)}
    def local_grid(fixed, moving, charge, shift):
        # 曲率与输出格数无关。用小格取出经过原傅里叶系数包围的全局导数界。
        with patch.dict(old.__globals__, {"N":8}):
            _, curvature = old(fixed,moving,charge,shift)
        base = acb_mat(fixed)
        for i in range(9):
            base[i,i] -= shift
        for i,j,_,_ in moving:
            base[i,i] += 1
            base[j,j] += 1
        exps = {k:acb(0,2*arb.pi()*charge*k/n).exp() for k in {v for pair in vertices for v in pair}}
        grid = {}
        for i,j in vertices:
            mat = acb_mat(base)
            for a,b,axis,u in moving:
                mat[a,b] = u*exps[(i,j)[axis]]
                mat[b,a] = mat[a,b].conjugate()
            grid[i%n,j%n] = mat.det()
        return grid, curvature
    settings = {"cuts":(arb(0),), "parts":8, "steps":1024}
    with (patch.dict(gauge["compensated_boxes"].__globals__,settings), patch.dict(gauge,settings),
          patch.dict(old.__globals__, {"N":n}), patch.dict(gauge["area"],{"determinant_grid":local_grid})):
        constants, weights = gauge["compensated_boxes"](reference,bands)
        return candidates(n,cells,(model,bands,reference,constants,weights))


def prior_candidates(parameters):
    coarse = candidates(128,product(range(128),repeat=2),parameters)
    assert len(coarse) == 1316
    fine = candidates(256, ((2*i+a,2*j+b) for i,j in coarse
                                        for a,b in product((0,1),repeat=2)),parameters)
    assert len(fine) == 4474
    # 每个整盒的正子空间已由前篇的整数乘法证书确认；在此重建其确切相位范围。
    for width, origins in area["BOXES"].items():
        for i,j in origins:
            for a,b in ((i,j),((-i-width)%256,(-j-width)%256)):
                fine.difference_update(product(range(a,a+width),range(b,b+width)))
    assert len(fine) == 1246
    model,bands,reference,_,_ = parameters
    with patch.dict(gauge["compensated_boxes"].__globals__, {"parts":8}):
        constants,weights = gauge["compensated_boxes"](reference,bands)
    fine = candidates(256,fine,(model,bands,reference,constants,weights))
    assert len(fine) == 930 and fine == {(255-i,255-j) for i,j in fine}
    return {(i,j) for i,j in fine if i<128}


def verify():
    # 源模型按各证书所需精度计算，调用结束时还原调用方的 FLINT 精度。
    with ctx.workprec(ctx.prec):
        verify_cover()


def verify_cover():
    parameters = area["gauge_parameters"]()
    original = prior_candidates(parameters)
    first = local_projection(parameters,original)
    assert len(original) == 465 and len(first) == 204
    print("反号代表母格数、合用局部逐级谱后余数",len(original),len(first),flush=True)
    final_parents = set()
    covered = set()
    for a,b,size,wanted in ((1,1,66,0),(1,3,108,14),(2,1,15,0),(2,3,15,0)):
        cells = {(i,j) for i,j in first if ((i+32)//64,(j+32)//64)==(a,b)}
        remaining = local_projection(parameters,cells)
        assert len(cells)==size and len(remaining)==wanted
        print("分组所邻四分周期、输入、余数",(a,b),len(cells),len(remaining),flush=True)
        final_parents.update(remaining)
        covered.update(cells)
    assert covered == first and len(final_parents) == 14
    last = fine_projection(parameters,final_parents)
    assert not last
    print("末组代表母格、规范投影闭子格、尚可有根的子格",len(final_parents),4*len(final_parents),len(last))


if __name__ == "__main__":
    verify()
