"""将完整弧图的九个精确轻频率用于一座参考塔和十二座同谱目标塔。"""
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb

equal = run_path(str(Path(__file__).with_name("ch39-equal-determinant-two-loop.py")))
q = equal["q"]


def light_levels(model, phase, *, charge=1, scan=(.84, 12.145), heavy_bound=None, radius_text="1e-8"):
    edges = model["edges"]
    n = len(model["sites"])
    weights = {d:model["rho"]*model["theta"](d) for _,_,d,_ in edges}
    ei,ej = np.array([(i,j) for i,j,_,_ in edges]).T
    lengths = np.array([float(weights[d]) for _,_,d,_ in edges])
    links = np.array([complex((v*phase.get(d,1))**charge) for _,_,d,v in edges])
    potential = np.array(list(map(float,model["V"])))
    def guess_count(energy):
        angle = np.sqrt(energy*lengths)
        on, off = angle/np.tan(angle), angle/np.sin(angle)
        diag = potential-energy+np.bincount(ei,on,minlength=n)+np.bincount(ej,on,minlength=n)
        matrix = np.diag(diag).astype(complex)
        matrix[ei,ej] = -links*off
        matrix[ej,ei] = matrix[ei,ej].conj()
        return np.count_nonzero(np.linalg.eigvalsh(matrix)<0)

    def count(energy):
        coeff = {}
        for d,weight in weights.items():
            angle = (energy*weight).sqrt()
            assert 0 < angle < arb.pi()
            off = angle/angle.sin()
            coeff[d] = off*angle.cos(), off
        matrix = acb_mat(n,n)
        for i in range(n):
            matrix[i,i] = model["V"][i]-energy
        for i,j,d,g in edges:
            on, off = coeff[d]
            matrix[i,i] += on
            matrix[j,j] += on
            matrix[i,j] = -off*(g*phase.get(d,1))**charge
            matrix[j,i] = matrix[i,j].conjugate()
        inertia = equal["native"]["six"]["spectrum"].__globals__["finite"]["negative_inertia"]
        return inertia(matrix,[1]*n,arb(0))

    target_radius = q(radius_text)
    assert target_radius > 0
    result = []
    for index in range(9):
        low,high = scan
        for _ in range(45):
            mid = (low+high)/2
            if guess_count(mid) <= index:
                low = mid
            else:
                high = mid
        center = arb(float((low+high)/2))
        radius = q("1e-8")
        left,right = center-radius,center+radius
        assert count(left) == index and count(right) == index+1
        if target_radius < radius:
            while right-left > 2*target_radius:
                mid = ((left+right)/2).mid()
                if count(mid) == index:
                    left = mid
                else:
                    right = mid
        result.append(left.union(right))
    if heavy_bound is not None:
        assert count(heavy_bound) == len(result)
    return result


def verify():
    model,_,_ = equal["shell"]()
    def levels(n):
        return light_levels(model,model["phases"](acb.zeta_zero(n).imag))
    reference = levels(35)
    centers = {36:("-.249540","24.20581"), 37:("-.249790","24.21019"),
               38:("-.250068","24.21521"), 39:("-.249910","24.21232"),
               40:("-.250037","24.21464"), 41:("-.250118","24.21615"),
               42:("-.249695","24.20850"), 43:("-.249720","24.20894")}
    for height, center in centers.items():
        target = levels(height)
        low = [v.log()/2-arb(32).log() for v in reference+12*target]
        heavy = arb(200000).log()/2-arb(32).log()
        w,ell = equal["root_boxes"]([(low,heavy)], center=center,iterations=4,
                                    rw_text="1e-8",rl_text="4e-7")[0]
        assert (w+q(".25") < 0) == (height in (38,40,41))
        assert (w+q(".25") > 0) == (height not in (38,40,41))
        scale = 1000*ell.exp()
        assert q("3.23e13") < scale < q("3.31e13")
        print(height, "完整连续弧轻谱与纯规范两圈交点",w.str(12),scale.str(12),flush=True)


if __name__ == "__main__":
    verify()
