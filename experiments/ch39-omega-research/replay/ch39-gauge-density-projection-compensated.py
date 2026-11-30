"""保留相位塔对数积对两圈开启积分的贡献，在参数子窗上分方向排除交点。"""
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
area = run_path(str(ROOT/"ch39-global-density-gauge-exclusion-area.py"))
tower, flow, square = (area[k] for k in ("tower", "flow", "square"))
charges, cuts, size = (area[k] for k in ("CHARGES", "CUTS", "N"))
pi, dot = flow["pi"], flow["dot"]
rows = ((115,-333,218), (1,-1,0), (0,-1,1), (1,0,-1), (1,1,-2))
probe = tuple(arb(x)/1000 for x in (36,28,33))
parts, steps = 4, 256


def projection(row):
    def left(matrix):
        return tuple(dot(row, col) for col in zip(*matrix))
    weak = left(flow["sm"]["B"])
    species = [left(mat) for _, mat in flow["species"]]
    weights = [(dot(row,b)+dot(vec,probe)/(4*pi))/(2*pi)
               for vec,(b,_) in zip(species,flow["species"])]
    return weak, species, weights


def prefix(L0, L1, rowspec):
    taylor = square["equal"]["taylor"]
    betas = [-b/(2*pi) for b in flow["sm"]["BETA"]]
    mat = [[-v/(8*pi**2) for v in col] for col in flow["sm"]["B"]]
    # A>3 时第一支递减、另两支递增，故两个孤立端点夹住纯标准模型短段。
    for i, col in enumerate(mat):
        slow = betas[i]+sum(v.min(arb(0)) for v in col)/3
        fast = betas[i]+sum(v.max(arb(0)) for v in col)/3
        assert fast < 0 if i == 0 else slow > 0
    ends = [taylor["advance"](flow["source"][:], L-8, betas, mat, 48) for L in (L0,L1)]
    gauge = [1/a.union(b) for a,b in zip(*ends)]
    at_left = [v-s-(L0-8)*b for v,s,b in zip(ends[0],flow["source"],betas)]
    return [dot(row,at_left)-arb(0).union(L1-L0)*dot(spec[0],gauge)/(8*pi**2)
            for row,spec in zip(rows,rowspec)]


def compensated_boxes(reference, bands):
    specs = [projection(row) for row in rows]
    endpoints = [(12+arb(j)/parts)*arb(10).log() for j in range(parts+1)]
    prefixes = [prefix(A,B,specs) for A,B in zip(endpoints,endpoints[1:])]
    constants = []
    for cut in cuts:
        tables = [ref + 12*[(max(a,cut) if i==0 else a).union(b).log()/2-arb(32).log()
                            for i,(a,b) in enumerate(bands[q])]
                  for q,ref in zip(charges,reference)]
        boxes = []
        for i,j in product(range(parts), repeat=2):
            wlo = -arb(9)/20+arb(i)/(20*parts)
            whi = wlo+arb(1)/(20*parts)
            w = wlo.union(whi)
            L = endpoints[j].union(endpoints[j+1])
            shifts = flow["mass_shifts"](w)
            assert all(max(v.upper() for v in table)+s<0 for table,s in zip(tables,shifts))
            observed = []
            flow["evolve"]((tables[0],square["charged"]["high"]), w,L,False,steps,heavy_span=8,
                           species_light=tables,split_down=True,
                           observe_heavy=lambda counts,gauge: observed.append((counts,gauge)))
            assert len(observed)==steps
            offsets = []
            for h,(row,(sm,vecs,weight)) in enumerate(zip(rows,specs)):
                integrated = arb(0)
                for counts,gauge in observed:
                    diff = [a-b for a,b in zip(gauge,probe)]
                    # 两个代数相同的区间，一个先合并物种，一个先合并规范指标。
                    separate = sum(n*dot(v,diff) for n,v in zip(counts,vecs))
                    combined = dot([sum(n*c for n,c in zip(counts,col)) for col in zip(*vecs)],diff)
                    integrated += dot(sm,gauge)+separate.intersection(combined)
                correction = prefixes[j][h]-integrated/(steps*pi**2)
                # 在 w 窗上同时移动五种荷。中心值加整窗导数约束三个变化的位移。
                wm = w.mid()
                shift_center = dot(weight, flow["mass_shifts"](wm))
                derivative = weight[1]*5/(1+5*w)-weight[2]*5/(1-5*w)
                derivative += weight[3]*(-1/(1-w)-4/(1+4*w))
                logshift = shift_center+derivative*(w-wm)
                base = dot(row,flow["source"])-dot(row,flow["sm"]["BETA"])*L/(2*pi)
                base += 117*logshift + sum(c*(sum(ref)-108*arb(32).log())
                                           for c,ref in zip(weight,reference))
                offsets.append(base+correction)
            boxes.append(offsets)
        constants.append(boxes)
    return constants, [spec[2] for spec in specs]


def verify():
    model, reference = square["geometry"](square["acb"].zeta_zero(35).imag)
    ctx.prec = 160
    bands = tower["rank_bounds"](model)
    constants, weights = compensated_boxes(reference,bands)
    surfaces, primaries, losses, det_floor = {}, {}, {}, {}
    for q in charges:
        fixed,moving = tower["fixed_and_moving"](model,q)
        surfaces[q] = area["determinant_grid"](fixed,moving,q,arb(0))
        for k,cut in enumerate(cuts[1:],1):
            shift = arb("1.001")*cut+arb(".00007")
            assert bands[q][1][0] > shift
            if bands[q][0][0] < cut:
                primaries[q,k] = area["determinant_grid"](fixed,moving,q,shift)
        losses[q] = (9*arb("1.001").log()-sum((1-arb(".00007")/a).log() for a,b in bands[q])).upper()
        det_floor[q] = sum(a.log() for a,b in bands[q]).exp().lower()
    count, single = 0, 0
    for i,j in product(range(size),repeat=2):
        k = max(level for level in range(len(cuts)) if all((q,level) not in primaries or
                area["enclosure"](primaries[q,level],i,j,1)>0 for q in charges))
        logs, corner_logs, errors = [], [], []
        for q in charges:
            det = area["enclosure"](surfaces[q],i,j,1)
            lo = max(det_floor[q],det.lower())
            assert lo <= det.upper()
            logs.append(lo.union(det.upper()).log()+(-losses[q]).union(0))
            grid, curvature = surfaces[q]
            corners = [grid[(i+u)%size,(j+v)%size].real for u,v in product((0,1),repeat=2)]
            corner_logs.append([val.log() for val in corners])
            least = min(val.lower() for val in corners)
            greatest = max(val.upper() for val in corners)
            error = curvature*(arb.pi()/size)**2
            # 在共同双线性权下，log 平均值与平均 log 的差由 Hoeffding 引理控制。
            small = max((1-error/least).lower(),(det_floor[q]/greatest).lower())
            large = (1+error/least).log()+(greatest/least).log()**2/8
            errors.append((small.log()-losses[q]).union(large))
        scores = []
        for weight in weights:
            samples = [dot(weight,vertex) for vertex in zip(*corner_logs)]
            interp = min(v.lower() for v in samples).union(max(v.upper() for v in samples))
            scores.append(6*(interp+dot(weight,errors)).intersection(dot(weight,logs)))
        single += all(not (box[0]+scores[0]).contains(0) for box in constants[k])
        count += all(any(not (b+s).contains(0) for b,s in zip(box,scores)) for box in constants[k])
    for tag,n in (("单投影",single),("五投影逐参数窗",count)):
        print(tag,"排除格数、归一面积、联合密度上界",n,Fraction(n,size**2),1-Fraction(n,size**2))
    assert count >= single >= 14806 and count >= 15068
    return count,single


if __name__ == "__main__":
    verify()
