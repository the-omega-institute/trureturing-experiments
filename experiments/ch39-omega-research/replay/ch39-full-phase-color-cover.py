"""用九站静态压缩与整数面积，构造覆盖完整双钟环面的单位正色谱目录。"""
from collections import defaultdict
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb

geometry = run_path(str(Path(__file__).with_name("ch39-rh-color-upper-density.py")))
model = geometry["model"]
six = geometry["six"]
P = 10**6  # 长度、密度和未归一化平方质量的有理格距为 1/P。
Q = 2**22  # 中心矩阵和谱分解见证的公分母。
heavy_budget = 65 * P**2 // 10000
bin_width = P // 2000


def ceil_div(a, b):
    return -((-a) // b)


def block(matrix, rows, cols):
    return acb_mat([[matrix[i,j] for j in cols] for i in rows])


def absolute(matrix):
    return acb_mat([[abs(x) for x in row] for row in matrix.tolist()])


def row_bound(matrix):
    return max(sum(abs(v) for v in row) for row in matrix.tolist())


def floor_ticks(value):
    return int((value*P).lower().floor().unique_fmpz())


def certify_reductions():
    geometry["study"]["source"]["native"]["refresh_geometry"]()
    grids = six["grids"](37257,(632,804)) + six["grids"](78597,(632,724,804))
    inertia = geometry["finite"]["negative_inertia"]
    static = model["matrix"](0, {})
    assert all(i < 9 and j < 9 for i,j,d,_ in model["edges"] if d in (724,804))
    sites = range(9)
    other = range(9,19)
    coupling = block(static,sites,other)
    correction = coupling * block(static,other,other).inv() * coupling.conjugate().transpose()
    assert inertia(block(static,other,other), [1]*10, 0) == 0
    assert row_bound(correction) < arb(".0001")
    assert row_bound(block(static,sites,sites)) < 18
    clock35 = model["phases"](acb.zeta_zero(35).imag)
    reference_schur = block(model["matrix"](0,clock35),sites,sites) - correction
    refs = [[], []]
    events = defaultdict(list)
    down = geometry["study"]["source"]["downward"]
    for grid_id,(scale, far) in enumerate(grids):
        mat = geometry["normalized"](scale, 35, far)
        rest = range(9,mat.nrows())
        D = block(mat,rest,rest)
        cross = block(mat,sites,rest)
        B = absolute(cross)
        G = D.inv()
        direct_schur = block(mat,sites,sites) - cross*G*cross.conjugate().transpose()
        assert row_bound(direct_schur-reference_schur) < arb("1e-36")
        assert inertia(D, [1]*len(rest), 160000) == 0
        c = row_bound(B * absolute(G) * B.transpose())
        assert row_bound(block(mat,sites,sites)) < 32 and c < 24
        # 交错与高能 Schur 补把每个高层钉在 [d_j, d_j+c+0.1]。
        assert c*160000/(160000-32) < c+arb(".1")
        values = six["spectrum"](scale,35,far)
        unit = (sum(v.log() for v in values[:9])/9).exp()
        assert arb("4.44204") < unit < arb("4.44212")
        refs[0].append([floor_ticks(v/unit) for v in values[:9]])
        refs[1].append([floor_ticks(unit/v) for v in values[:9]])
        span = c + arb(".1")
        for ref in values[9:]:
            assert ref > span
            events[-down(-unit/(ref-span))].append((grid_id,-down(-(ref+span)/unit)))
            events[down(unit/ref)].append((grid_id,-down(ref/unit)))
    area, last = 0, max(events)
    rates = [0]*len(grids)
    for end in sorted({0,*events},reverse=True):
        area += (last-end)*max(0,max(rates))
        for i,rate in events.get(end,()):
            rates[i] += rate
        last = end
    heavy = arb(area)/geometry["study"]["ticks"]**2
    assert heavy < arb(heavy_budget)/P**2
    assert arb(".0001") + arb(18)*24/(160000-18) < arb(".003")
    print("所有高层共同支配密度的质量上界", heavy.str(10), flush=True)
    return tuple(np.min(r,axis=0) for r in refs)


def quantize(z):
    # 每个实分量与所取有理数相差至多 1/Q。
    result = []
    for component in (z.real, z.imag):
        integer = int(((component*Q).mid()+arb(1)/2).floor().unique_fmpz())
        assert abs(component*Q-integer) < 1
        result.append(integer)
    return result


def centers(n):
    fixed = model["matrix"](0,{724:0,804:0})
    base = np.array([[quantize(fixed[i,j]) for j in range(9)] for i in range(9)],dtype=np.int64)
    tables = {}
    for d in (724,804):
        table = np.zeros((n,9,9,2),dtype=np.int64)
        links = [(i,j,g) for i,j,kind,g in model["edges"] if kind == d]
        for t in range(n):
            phase = acb(0,arb.pi()*(2*t+1)/n).exp()
            for i,j,g in links:
                u,v = quantize(-g*phase)
                table[t,i,j] = u,v
                table[t,j,i] = u,-v
        tables[d] = table
    return base, tables[724], tables[804]


def center_values(matrix):
    # LAPACK 只提出见证。以下矩阵乘法和排序条件用有界 int64 验证。
    real, imag = matrix[...,0], matrix[...,1]
    values, vectors = np.linalg.eigh((real+1j*imag)/Q)
    lam = np.rint(values*Q).astype(np.int64)
    u = np.rint(vectors.real*Q).astype(np.int64)
    v = np.rint(vectors.imag*Q).astype(np.int64)
    assert np.max(np.abs(real)+np.abs(imag)) <= 18*Q
    assert np.max(np.abs(u)) <= Q and np.max(np.abs(v)) <= Q
    assert np.max(np.abs(lam)) <= 20*Q and np.all(np.diff(lam) >= 0)
    # 每个乘积和的绝对值在 400 Q² 以内，连同下述范数常数均在 int64 内。
    rr = real@u - imag@v - u*lam[:,None,:]
    ri = real@v + imag@u - v*lam[:,None,:]
    ut, vt = u.transpose(0,2,1), v.transpose(0,2,1)
    gr = ut@u + vt@v - Q**2*np.eye(9,dtype=np.int64)
    gi = ut@v - vt@u
    r = 9*int(np.max(np.abs(rr)+np.abs(ri)))
    g = 9*int(np.max(np.abs(gr)+np.abs(gi)))
    # 极分解将见证换成酉基，原中心各项舍入的行和另计 36/Q。
    assert g < Q**2 and (r + 40*g + 36*Q)*1000 < Q**2
    return lam


def local_ranges(lam, n):
    # 钟边构成外六站到内三站的二分图，度至多 2、4，算子范数小于 3 倍角半宽。
    links = [(i,j) for i,j,d,_ in model["edges"] if d in (724,804)]
    assert all(i<6<=j<9 for i,j in links)
    assert max(sum(i==k for i,_ in links) for k in range(6)) <= 2
    assert max(sum(j==k for _,j in links) for k in range(6,9)) <= 4
    error = ceil_div(3*22*P,7*n) + 1000
    return lam*P//Q - error - 3000, ceil_div(lam*P,Q) + error


def rectangles(lower, upper, reference):
    safe = np.maximum(lower,P//10)
    heights = ceil_div(upper*P,4442040)
    ends = ceil_div(4442120*P,safe*bin_width)*bin_width
    ref_height, ref_end = (np.broadcast_to(a,lower.shape) for a in reference)
    heights = np.concatenate((heights,-ref_height),axis=1)
    ends = np.concatenate((ends,ref_end//bin_width*bin_width),axis=1)
    return heights, ends


def rectangle_area(lower, upper, reference):
    valid = np.all(lower >= P//10, axis=1)
    heights, ends = rectangles(lower,upper,reference)
    ids = np.argsort(-ends,axis=1)
    rates = np.take_along_axis(heights,ids,axis=1).cumsum(axis=1)
    widths = -np.diff(np.take_along_axis(ends,ids,axis=1),axis=1,append=0)
    area = np.sum(np.maximum(0,rates)*widths,axis=1) + heavy_budget
    return np.where(valid,area,10*P**2)


def certified_cells():
    reference = certify_reductions()
    pending = np.array([[0,0]],dtype=np.int64)
    leaves = []
    for depth in range(14):
        n = 2**depth
        base, a, b = centers(n)
        children = []
        for start in range(0,len(pending),512):
            cells = pending[start:start+512]
            matrix = base + a[cells[:,0]] + b[cells[:,1]]
            lower, upper = local_ranges(center_values(matrix),n)
            areas = rectangle_area(lower,upper,reference)
            accept = (depth >= 8) & (areas < 985*P**2//1000)
            for cell,lo,hi in zip(cells[accept],lower[accept],upper[accept]):
                leaves.append((depth,*map(int,cell),lo,hi))
            children.extend(2*cells[~accept]+offset for offset in ((0,0),(0,1),(1,0),(1,1)))
        pending = np.concatenate(children)
        if len(pending)==0:
            break
    assert len(pending)==0
    assert sum(4**(depth-d) for d,*_ in leaves)==4**depth
    print("覆盖全相位的二分胞数与最大深度",len(leaves),depth,flush=True)
    return reference, leaves, depth


def group_backgrounds(reference, leaves, depth):
    # 先将相邻胞的九层逐层包围，再按真正需要的分段密度跨区域合组。
    layers = [dict() for _ in range(depth+1)]
    for d,i,j,lo,hi in leaves:
        layers[d][i,j] = (lo,hi)
    for d in range(depth,0,-1):
        level = layers[d]
        parents = defaultdict(list)
        for key in level:
            parents[key[0]//2,key[1]//2].append(key)
        complete = [(parent,keys) for parent,keys in parents.items() if len(keys)==4]
        if not complete:
            continue
        lo = np.array([np.min([level[k][0] for k in keys],axis=0) for _,keys in complete])
        hi = np.array([np.max([level[k][1] for k in keys],axis=0) for _,keys in complete])
        bounds = rectangle_area(lo,hi,reference)
        for ix,(parent,keys) in enumerate(complete):
            if bounds[ix] < 985*P**2//1000:
                layers[d-1][parent] = (lo[ix],hi[ix])
                for key in keys:
                    del level[key]
    assert sum(len(level)*4**(depth-d) for d,level in enumerate(layers))==4**depth
    keys = [(d,*k) for d,level in enumerate(layers) for k in sorted(level)]
    tiles = [layers[d][i,j] for d,i,j in keys]
    lo,hi = (np.array(array) for array in zip(*tiles))
    heights,ends = rectangles(lo,hi,reference)
    ends //= bin_width
    length = int(np.max(ends))
    # 每个候选密度都作用在同一条逆质量轴上的有理等宽小区间。
    catalogs = []
    routing = {}
    order = np.argsort(-rectangle_area(lo,hi,reference),kind="stable")
    for idx in order:
        change = np.zeros(length+1,dtype=np.int64)
        change[0] = np.sum(heights[idx])
        np.add.at(change,ends[idx],-heights[idx])
        profile = np.maximum(0,np.cumsum(change[:-1]))
        assert np.sum(profile)*bin_width+heavy_budget < P**2
        best, increment = None, P**2
        for j,previous in enumerate(catalogs):
            extra = int(np.sum(np.maximum(0,profile-previous)))
            if extra < increment and (extra + np.sum(previous))*bin_width+heavy_budget < P**2:
                best, increment = j, extra
                if extra == 0:
                    break
        if best is None:
            best = len(catalogs)
            catalogs.append(profile)
        else:
            np.maximum(catalogs[best],profile,out=catalogs[best])
        routing[keys[idx]] = best
        assert np.all(profile <= catalogs[best])
    maximum = max(int(np.sum(profile))*bin_width+heavy_budget for profile in catalogs)
    assert len(routing)==len(tiles) and len(catalogs)<=227 and maximum < P**2
    print("合并后的相位块数、固定背景份数、最大构造质量上界",
          len(tiles),len(catalogs),(arb(maximum)/P**2).str(13))
    return catalogs, routing


def verify():
    return group_backgrounds(*certified_cells())


if __name__ == "__main__":
    verify()
