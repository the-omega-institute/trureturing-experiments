"""在第 10594、10593 枚真实双钟附近，对两角独立变动的整片区域认证高能根数。"""
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb, ctx

decade = run_path(str(Path(__file__).with_name("ch39-charged-unification-decade.py")))
charged, equal = decade["charged"], decade["equal"]
keys = (724, 804)
sign_pairs = tuple(product((-1, 1), repeat=2))


def angles_at(center, x, y):
    return {k: center[k]*acb(0, t).exp() for k, t in zip(keys, (x, y))}


def pencil(model, phases, charge, energy):
    n = len(model["sites"])
    matrix = acb_mat(n, n)
    for i, v in enumerate(model["V"]):
        matrix[i, i] = v-energy
    coeff = {}
    for i, j, d, u in model["edges"]:
        if d not in coeff:
            t = (energy*model["rho"]*model["theta"](d)).sqrt()
            assert 0 < t < arb.pi()
            off = t/t.sin()
            coeff[d] = (off*t.cos(), off)
        on, off = coeff[d]
        matrix[i, i] += on
        matrix[j, j] += on
        matrix[i, j] = -off*(u*phases.get(d, 1))**charge
        matrix[j, i] = matrix[i, j].conjugate()
    return matrix, max(coeff[k][1].upper() for k in keys)


def positive(matrix):
    """区间 LDL*，实对角枢轴均严格为正即通过。"""
    n = matrix.nrows()
    for j in range(n):
        pivot = matrix[j, j].real
        if not pivot > 0:
            return False
        for k in range(j+1, n):
            ratio = matrix[k, j]/pivot
            for i in range(j+1, k+1):
                matrix[k, i] -= ratio*matrix[i, j].conjugate()
    return True


def sign_subspace(model, center, corners, charge, radius, degrees, energy, rank, sign):
    """各角的同一子空间定号，预扣双线性插值误差的算子范数。"""
    central, max_off = pencil(model, center, charge, energy)
    approx = np.array(central.tolist(), dtype=complex)
    _, columns = np.linalg.eigh(sign*approx)
    # 最大正方向先消元。双精度向量当作精确二进有理数送入区间证明。
    trial = acb_mat(columns[:, ::-1][:, :rank].tolist())
    adjoint = trial.conjugate().transpose()
    gram = adjoint*trial
    error = max_off*max(degrees)*charge**2*radius**2/2
    for phases in corners:
        matrix, _ = pencil(model, phases, charge, energy)
        if not positive((adjoint*matrix*trial)*sign-gram*error):
            return False
    return True


def squared_levels(model, center, radius, degrees, charge):
    corners = [angles_at(center, sx*radius, sy*radius) for sx, sy in sign_pairs]
    guesses = [charged["arc"]["light_levels"](model, p, charge=charge, scan=(0, 16))
               for p in corners]
    result = []
    for j, at_corners in enumerate(zip(*guesses)):
        lo = min(v.lower() for v in at_corners)
        hi = max(v.upper() for v in at_corners)
        ends = []
        for direction, tip, rank in ((-1, lo, 19-j), (1, hi, j+1)):
            pad = (hi-lo)/16+arb("1e-7")
            for _ in range(18):
                energy = tip + direction*pad
                if sign_subspace(model, center, corners, charge, radius, degrees,
                                 energy, rank, -direction):
                    ends.append(energy)
                    break
                pad *= 2
            else:
                raise AssertionError("未取得轻频率界")
        result.append(ends[0].union(ends[1]))
    # 同一能量以下恰有九层，首个弧内 Dirichlet 极点也在其上。
    for rank, sign in ((9, -1), (10, 1)):
        assert sign_subspace(model, center, corners, charge, radius, degrees, arb(20000), rank, sign)
    return result


def root_region(tables):
    """根盒大小随相位谱的不确定度选择，对同一谱族统一收缩。"""
    w, ell = arb("-.4434405338"), arb("28.772807513")
    mass = (tables[0], charged["high"])
    # 先用谱区间的中点给出数值种子，最终全部判断均使用整张谱表。
    mids = [[x.mid() for x in row] for row in tables]
    for _ in range(2):
        (a,c), (b,d) = equal["transverse"]["sensitivity"](
            (mids[0], charged["high"]), w, ell, 256, species_light=mids, split_down=True)
        det = a.mid()*d.mid()-b.mid()*c.mid()
        end = equal["taylor"]["end"]((mids[0], charged["high"]), w, ell,
                                      species_light=mids, split_down=True)
        f, g = end[0]-end[1], end[2]-end[1]
        w, ell = (w-(d.mid()*f-b.mid()*g)/det).mid(), (ell-(-c.mid()*f+a.mid()*g)/det).mid()
    end = equal["taylor"]["end"](mass, w, ell, species_light=tables, split_down=True)
    f, g = end[0]-end[1], end[2]-end[1]
    for rw_text in (".0005", ".001", ".002", ".003", ".004", ".005", ".006", ".007", ".008"):
        rw = arb(rw_text)
        radii = (rw, 18*rw)
        boxes = tuple(x+arb(0,r) for x,r in zip((w,ell),radii))
        if not arb("-.45") < boxes[0] < arb("-.40"):
            continue
        assert arb("1e15") < 1000*boxes[1].exp() < arb("1e16")
        (a,c), (b,d) = equal["transverse"]["sensitivity"](
            mass, *boxes, 1024, species_light=tables, split_down=True)
        det = a.mid()*d.mid()-b.mid()*c.mid()
        assert not det.contains(0)
        costs = []
        for i,(u,v) in enumerate(((d.mid()/det,-b.mid()/det),(-c.mid()/det,a.mid()/det))):
            norm = abs(int(i==0)-u*a-v*c)*radii[0]+abs(int(i==1)-u*b-v*d)*radii[1]
            costs.append((abs(u*f+v*g)+norm)/radii[i])
        if all(cost < 1 for cost in costs):
            return boxes
    raise AssertionError("尚未验证此相位小格的收缩盒")


def tables_for(model, reference, center, radius):
    degrees = [0]*19
    for i,j,d,_ in model["edges"]:
        if d in keys:
            degrees[i] += 1
            degrees[j] += 1
    tables = []
    for charge, ref in zip(charged["charges"], reference):
        levels = squared_levels(model, center, radius, degrees, charge)
        target = [v.log()/2-arb(32).log() for v in levels]
        tables.append(ref+12*target)
    return tables


def geometry(reference_height):
    ctx.prec = 384
    native = equal["native"]
    native["refresh_geometry"]()
    model = native["six"]["spectrum"].__globals__["finite"]["pencil"].__globals__["model"]
    reference = charged["phase_spectra"](model, model["phases"](arb(reference_height)))
    return model, reference


def check_strip(task):
    index, x_pos, reference_height, target_height = task
    model, reference = geometry(reference_height)
    origin = model["phases"](arb(target_height))
    radius = arb(".008" if index == 10594 else ".001")/4
    ws, ls = [], []
    for y_pos in (-3, -1, 1, 3):
        center = angles_at(origin, x_pos*radius, y_pos*radius)
        tables = tables_for(model, reference, center, radius)
        box = root_region(tables) if index == 10594 else None
        _, contained = decade["classify"](tables, box)
        assert bool(contained) == (index == 10594)
        if box:
            ws.append(box[0])
            ls.append(box[1])
    if ws:
        w = min(t.lower() for t in ws).union(max(t.upper() for t in ws))
        ell = min(t.lower() for t in ls).union(max(t.upper() for t in ls))
        scale = 1000*ell.exp()
        assert arb("-.4494") < w < arb("-.4373") and arb("2.87e15") < scale < arb("3.42e15")
        return index, x_pos, w.str(7, more=True), scale.str(7, more=True)
    return index, x_pos, "全窗无根"


def check_opposite(heights):
    model, ref = geometry(heights[35])
    for index, step in ((10594, "-.015"), (10593, ".002")):
        origin = model["phases"](arb(heights[index]))
        print(index, "实际钟角", *(origin[k].arg().str(13) for k in keys), flush=True)
        p = angles_at(origin, arb(step), arb(step))
        target = charged["phase_spectra"](model, p)
        tables = [a+12*b for a,b in zip(ref,target)]
        box = None
        if index == 10593:
            box = decade["branches"]["root_box"](tables, "-.4003501534", "28.25186201", 117)
            assert arb("-.45") < box[0] < arb("-.40") and arb("1e15") < 1000*box[1].exp() < arb("1e16")
        _, contained = decade["classify"](tables, box)
        assert bool(contained) == (index == 10593)
        print(index, "两个角同时加", step, "弧度，全窗根数", int(bool(contained)), flush=True)


if __name__ == "__main__":
    from argparse import ArgumentParser
    from concurrent.futures import ProcessPoolExecutor

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    hardy = run_path(str(Path(__file__).with_name("ch39-prime-hardy-gram-gauge.py")))
    heights = {n: hardy["bracket"](n).str(40, more=True) for n in (35,10593,10594)}
    tasks = [(n, x, heights[35], heights[n]) for n, x in product((10594, 10593), (-3, -1, 1, 3))]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for result in pool.map(check_strip, tasks):
            print(*result, flush=True)
    check_opposite(heights)
