"""在同一双钟网格上比较闭窗规范投影与严格闭合磁单线的完整指数。"""
from fractions import Fraction
from itertools import product
import os
from pathlib import Path
from runpy import run_path

# 按单路线性代数预算复算这些候选空间。
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
gauge = run_path(str(ROOT / "ch39-gauge-density-projection-compensated.py"))
closed = run_path(str(ROOT / "ch39-closed-five-link-three-clock38.py"))


def gauge_parameters():
    tower, square = gauge["tower"], gauge["square"]
    model, reference = square["geometry"](square["acb"].zeta_zero(35).imag)
    ctx.prec = 160
    bands = tower["rank_bounds"](model)
    constants, weights = gauge["compensated_boxes"](reference, bands)
    return model, bands, reference, constants, weights


def gauge_candidates(size, cells, parameters):
    model, bands, _, constants, weights = parameters
    area, tower = gauge["area"], gauge["tower"]
    # 原行列式和四角包围共用同一模块的网格常数。
    area["determinant_grid"].__globals__["N"] = size
    charges, cuts, dot = (gauge[k] for k in ("charges", "cuts", "dot"))
    surfaces, primary, losses, floors = {}, {}, {}, {}
    for q in charges:
        fixed, moving = tower["fixed_and_moving"](model, q)
        surfaces[q] = area["determinant_grid"](fixed, moving, q, arb(0))
        for level, cut in enumerate(cuts[1:], 1):
            shift = arb("1.001")*cut + arb(".00007")
            assert bands[q][1][0] > shift
            if bands[q][0][0] < cut:
                primary[q, level] = area["determinant_grid"](fixed, moving, q, shift)
        losses[q] = (9*arb("1.001").log() -
                     sum((1-arb(".00007")/a).log() for a,b in bands[q])).upper()
        floors[q] = sum(a.log() for a,b in bands[q]).exp().lower()

    candidates = set()
    for i, j in cells:
        level = max(k for k in range(len(cuts)) if all((q,k) not in primary or
                    area["enclosure"](primary[q,k], i, j, 1)>0 for q in charges))
        logs, vertices, errors = [], [], []
        for q in charges:
            grid, curvature = surfaces[q]
            det = area["enclosure"](surfaces[q], i, j, 1)
            lower = max(floors[q], det.lower())
            assert lower <= det.upper()
            logs.append(lower.union(det.upper()).log() + (-losses[q]).union(0))
            corners = [grid[(i+u)%size,(j+v)%size].real for u,v in product((0,1), repeat=2)]
            vertices.append([v.log() for v in corners])
            low = min(v.lower() for v in corners)
            high = max(v.upper() for v in corners)
            error = curvature*(arb.pi()/size)**2
            small = max((1-error/low).lower(), (floors[q]/high).lower())
            large = (1+error/low).log()+(high/low).log()**2/8
            errors.append((small.log()-losses[q]).union(large))
        scores = []
        for weight in weights:
            samples = [dot(weight, vertex) for vertex in zip(*vertices)]
            interp = min(v.lower() for v in samples).union(max(v.upper() for v in samples))
            scores.append(6*(interp+dot(weight, errors)).intersection(dot(weight, logs)))
        if any(all((b+s).contains(0) for b,s in zip(box, scores)) for box in constants[level]):
            candidates.add((i,j))
    return candidates


# 只为确定复算预算而预选的方盒。每盒必须通过下方的整数正定检验。
BOXES = {
    8: (
        (0,0), (0,120), (0,128), (0,248), (8,128), (0,8), (8,0), (8,8),
    ),
    4: (
        (0,60), (0,64), (0,116), (0,136), (0,188), (0,192), (4,136), (4,140),
        (8,124), (8,136), (8,140), (12,136), (60,0), (60,124), (60,252), (64,0),
        (64,128), (64,252), (112,244), (112,248), (116,0), (116,116), (116,120), (116,124),
        (116,240), (116,244), (116,248), (116,252), (120,0), (120,4), (120,116), (120,120),
        (120,124), (120,128), (120,240), (120,244), (120,248), (120,252), (124,0), (124,4),
        (124,8), (124,116), (124,120), (124,124), (124,128), (124,132), (124,244), (124,248),
        (124,252), (0,140), (0,244), (8,252), (12,140), (60,128), (64,124), (68,0),
        (112,252), (0,68), (56,252), (124,240), (120,132), (0,196), (4,64), (4,192),
        (60,248), (64,4), (116,128), (4,116), (8,120), (116,4), (120,8), (124,136),
        (68,4), (0,184), (4,68), (4,196), (56,124), (56,248), (68,128), (68,252),
    ),
    2: (
        (0,58), (0,114),
    ),
}
SCALE = 2**20
WORK_SCALE = 2**25


def quantize(block):
    """以分母 SCALE 取高斯整数近似，每个复元素误差小于 1/SCALE。"""
    real = np.empty((block.nrows(), block.ncols()), dtype=np.int64)
    imag = np.empty_like(real)
    for i in range(block.nrows()):
        for j in range(block.ncols()):
            scaled = block[i,j] * SCALE
            a, b = round(float(scaled.real)), round(float(scaled.imag))
            assert abs(scaled - acb(a,b)) < 1
            real[i,j], imag[i,j] = a, b
    return real, imag


def certificate_data():
    ctx.prec = 128
    edges, sites = closed["paths"]()
    base, inverse_error, coeff = closed["base_candidate"](sites)
    assert inverse_error < arb(1)/10**6
    free, free_gap = closed["prior"]["inertia_gap"](base)
    assert free == [518,518] and free_gap > inverse_error
    base_int = quantize(base)
    offset = {v: 4*i for i,v in enumerate(sites)}
    links = [(offset[v], offset[closed["shift"](v, closed["STEPS"][j])], j, p, q)
             for (v,j),(p,q) in edges.items()]
    # 每行有 1036 个自由逆舍入，至多 10 条入射边各加 4 个跳跃及 4 个对角舍入。
    assert all(sum(source == i or target == i for source,target,*_ in links) <= 10
               for i in offset.values())
    assert inverse_error + arb(1036+80)/SCALE < arb(1)/256
    g5 = acb_mat(np.diag([1,1,-1,-1]).tolist())
    source_abs = [-c*g5 for c in coeff]
    target_abs = [-g5*c for c in coeff]
    # C = -γ5 P，其中 P=(1-γ(v))/2 的两个本征值均为正。
    identity = acb_mat(np.eye(4,dtype=int).tolist())
    for c, p in zip(coeff, target_abs):
        contrast = identity - 2*p
        square = contrast * contrast
        assert all(square[i,j].contains(arb(4)/5 if i == j else 0)
                   for i,j in product(range(4),repeat=2))
        assert all((c+g5*p)[i,j].contains(0) for i,j in product(range(4),repeat=2))
        for size in range(1,5):
            minor = acb_mat([[p[i,j] for j in range(size)] for i in range(size)]).det()
            assert minor.real > 0 and minor.imag.contains(0)
    return base_int, links, coeff, source_abs, target_abs


def lower_matrix(data, i, j, width, sign=1):
    base, links, coeff, source_abs, target_abs = data
    real, imag = [sign*a for a in base]
    unit = arb.pi()/128
    alpha, beta = ((2*i+width)*unit/2, (2*j+width)*unit/2)
    radius = width*unit/2
    cache = {}
    for a, b, k, p, q in links:
        key = k, p, q
        if key not in cache:
            # d 是相位到中心的弦长上界。采用闭方盒对角补偿。
            d = min(arb(2), (abs(p)+abs(q))*radius)
            hop = sign*coeff[k]*(acb(0, p*alpha+q*beta).exp()-1)
            cache[key] = (quantize(hop), quantize(-d*source_abs[k]), quantize(-d*target_abs[k]))
        (hr,hi), (lr,li), (rr,ri) = cache[key]
        u, v = slice(a,a+4), slice(b,b+4)
        real[u,v] += hr
        imag[u,v] += hi
        real[v,u] += hr.T
        imag[v,u] -= hi.T
        real[u,u] += lr
        imag[u,u] += li
        real[v,v] += rr
        imag[v,v] += ri
    real[np.diag_indices_from(real)] -= SCALE//256
    assert np.array_equal(real, real.T) and np.array_equal(imag, -imag.T)
    return real, imag


def int_product(a, b):
    # 精确点积，乘积与部分和的绝对上界以 Python 整数检查。
    assert a.shape[1]*int(np.max(np.abs(a)))*int(np.max(np.abs(b))) < 2**60
    return np.einsum("ik,jk->ij", np.ascontiguousarray(a), np.ascontiguousarray(b.T),
                     dtype=np.int64, optimize=False)


def complex_product(a, b, c, d):
    ac, bd = int_product(a,c), int_product(b,d)
    return ac-bd, int_product(a+b,c+d)-ac-bd


def positive_directions(real, imag, rank=516):
    # 仅用浮点本征矢提名给定维数的方向，随后用整数合同验证。
    _, vecs = np.linalg.eigh((real+1j*imag)/SCALE)
    vecs = vecs[:, -rank:]
    u = np.rint(SCALE*vecs.real).astype(np.int64)
    v = np.rint(SCALE*vecs.imag).astype(np.int64)
    wr, wi = complex_product(real,imag,u,v)
    divisor = SCALE**2//WORK_SCALE
    wr = (wr+divisor//2)//divisor
    wi = (wi+divisor//2)//divisor
    pr, pi = complex_product(u.T,-v.T,wr,wi)
    # 压缩矩阵按 SCALE*WORK_SCALE 计量。W 每个复元素的实虚舍入和至多 1/WORK_SCALE。
    assert 2*pr.shape[1]*max(int(np.max(np.abs(pr))),int(np.max(np.abs(pi)))) < 2**62
    off = np.abs(pr)+np.abs(pi)
    np.fill_diagonal(off,0)
    correction = rank*int(np.max(np.sum(np.abs(u)+np.abs(v),axis=0)))
    lower = int(np.min(np.diag(pr)-np.sum(off,axis=1)))-correction
    assert lower > 0
    return Fraction(lower,SCALE*WORK_SCALE)


def central_index(data):
    # 环面原点两侧各六个细格。两边各 518 个方向保证整盒始终可逆。
    bounds = [positive_directions(*lower_matrix(data,-6,-6,12,sign),rank=518)
              for sign in (-1,1)]
    radius = 6*arb.pi()/128
    def check(center, width):
        assert all(abs(acb(0,t).exp().arg())+width < radius for t in center)
    for zero in (48067,48068):
        check(closed["prior"]["search"]["clocks"](zero), arb(6)/1000)
    for indices, width in (((16491493,154265),arb(1)/1000), ((382422,382535),arb.pi()/2**24)):
        check([(2*j+1)*arb.pi()/2**24 for j in indices], width)
    print("原点闭盒净零半宽及正负合同下界", radius.str(12), [float(v) for v in bounds],flush=True)


def verify():
    parameters = gauge_parameters()
    coarse = gauge_candidates(128, product(range(128), repeat=2), parameters)
    assert len(coarse) == 1316
    tested = {(2*i+u,2*j+v) for i,j in coarse for u,v in product((0,1), repeat=2)}
    fine = gauge_candidates(256, tested, parameters)
    assert len(fine) == 4474
    print("规范投影，128 格候选及细分后的 256 格候选", len(coarse), len(fine), flush=True)
    data = certificate_data()
    central_index(data)
    remaining = set(fine)
    least = 1
    for width, origins in BOXES.items():
        for i, j in origins:
            least = min(least, positive_directions(*lower_matrix(data,i,j,width)))
            for a,b in ((i,j), ((-i-width)%256,(-j-width)%256)):
                remaining.difference_update(product(range(a,a+width), range(b,b+width)))
        print("证毕方盒边长、代表盒数、联合候选格数",width,len(origins),len(remaining),flush=True)
    assert len(remaining) == 1246
    print("合同严格下界", float(least), flush=True)
    model, bands, reference, _, _ = parameters
    ctx.prec = 160
    gauge["compensated_boxes"].__globals__["parts"] = 8
    constants, weights = gauge["compensated_boxes"](reference, bands)
    final = gauge_candidates(256, remaining, (model,bands,reference,constants,weights))
    assert len(final) == 930
    print("八乘八规范参数子窗后的候选数及联合面积上界", len(final), Fraction(len(final),256**2),flush=True)


if __name__ == "__main__":
    verify()
