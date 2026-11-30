"""用完整核的标量能量夹逼认证整段质量上两个实际零点的最小共同荷。"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
area = run_path(str(ROOT / "ch39-joint-gauge-chiral-index-area.py"))
closed, np = area["closed"], area["np"]
SCALE = 2**22
PAD = F(1,10000)
WIDTH = F(1,5000000)


def ball(value):
    return arb(value.numerator)/value.denominator


def green_terms(sites, mass, energy, spin):
    # (H-zI)^(-1)=(H+zI)/(H²-z²)；两个符号共享一次精确区间 Fourier 变换。
    roots = [acb(0,2*arb.pi()*j/13).exp() for j in range(13)]
    data = []
    for k in product(range(13),repeat=4):
        phases = [roots[j%13] for j in (*k,-sum(k))]
        w = 5-ball(mass)-sum(v.real for v in phases)
        sins = [v.imag for v in phases]
        total = sum(sins)
        den = w*w+sum(v*v for v in sins)-total*total/5-ball(energy)**2
        assert den>0
        data.extend(v/den for v in (w,*sins,ball(energy)))
    transform = acb_mat([[roots[a*j%13]/13 for j in range(13)] for a in range(13)])
    for _ in range(4):
        out = transform*acb_mat(13,13**3*7,data)
        data = [out[a,7*((b*13+c)*13+d)+j]
                for b,c,d,a in product(range(13),repeat=4) for j in range(7)]
    coords = np.asarray(sites)
    ids = ((coords[:,None]-coords[None,:])%13) @ np.array([13**3,13**2,13,1])
    blocks = {}
    for code in np.unique(ids):
        row = data[7*code:7*code+7]
        blocks[int(code)] = (sum((s*x for s,x in zip(spin,row[:6])),acb_mat(4,4)),row[6])
    return ids, blocks


def free_inverse(ids, blocks, sign, coeff):
    n = len(ids)
    identity = acb_mat(np.eye(4,dtype=int).tolist())
    values = {key:(v+sign*t*identity).tolist() for key,(v,t) in blocks.items()}
    g = acb_mat(4*n,4*n)
    for i in range(n):
        for j in range(n):
            local = values[ids[i,j]]
            for a,b in product(range(4),repeat=2):
                g[4*i+a,4*j+b] = local[a][b]
    # 沿用已验证的自由逆残差证书，传入当前质量与标量能量处的压缩。
    with patch.dict(closed["prior"], {"local_green":lambda _: (g,coeff)}):
        base,error,_ = closed["base_candidate"](range(n))
    assert error < arb(1)/10**6
    return area["quantize"](base)


def magnetic(edges,sites,coeff):
    offsets = {v:4*i for i,v in enumerate(sites)}
    degree = dict.fromkeys(sites,0)
    for x,j in edges:
        degree[x] += 1
        degree[closed["shift"](x,closed["STEPS"][j])] += 1
    assert max(degree.values())<=10
    assert [max(abs(p)+abs(q) for (x,j),(p,q) in edges.items() if j==d)
            for d in range(5)] == [3,3,2,2,5]
    out = {}
    for zero in (48067,48068):
        a,b = closed["prior"]["search"]["clocks"](zero)
        for charge in range(1,17):
            blocks = []
            cache = {}
            for (x,j),(p,q) in edges.items():
                if (j,p,q) not in cache:
                    cache[j,p,q] = area["quantize"](coeff[j]*(acb(0,charge*(p*a+q*b)).exp()-1))
                rr,ii = cache[j,p,q]
                u = offsets[x]
                v = offsets[closed["shift"](x,closed["STEPS"][j])]
                s,t = slice(u,u+4),slice(v,v+4)
                blocks.append((s,t,rr,ii))
            out[zero,charge] = blocks
    return out


def assembled(base, blocks):
    re,im = [v.copy() for v in base]
    for s,t,rr,ii in blocks:
        re[s,t] += rr
        im[s,t] += ii
        re[t,s] += rr.T
        im[t,s] -= ii.T
    return re,im


def directions(matrix, sign, rank):
    real, imag = (sign*x for x in matrix)
    # 自由逆取整每行 1036 项，最多十条改边各四项，另有真实逆误差。
    assert F(1036+40,SCALE)+F(1,10**6)<F(1,2048)
    real[np.diag_indices_from(real)] -= SCALE//2048
    return area["positive_directions"](real,imag,rank)


def verify():
    with ctx.workprec(128), patch.dict(area["quantize"].__globals__,
                                      {"SCALE":SCALE,"WORK_SCALE":2**26}):
        edges,sites = closed["paths"]()
        _,hops = closed["prior"]["original"]["source"]["transport"](None)
        coeff = [acb_mat([[h[2*i,2*j] for j in range(4)] for i in range(4)]) for h in hops]
        spin = [acb_mat(np.diag([1,1,-1,-1]).tolist())]
        spin.extend((h-h.conjugate().transpose())*acb(0,1) for h in coeff)
        defects = magnetic(edges,sites,coeff)
        assert 30*16*WIDTH < PAD
        # 每一质量子窗 m_c±r 当中的双角还可各移动 WIDTH。
        bins = [(F(139,40),F(1,40),True)]
        bins.extend((F(69,20)+F(2*j+1,160),F(1,160),False) for j in range(4))
        low_margin = F(1)
        for center,radius,wide in bins:
            energy = radius+PAD
            ids,blocks = green_terms(sites,center,energy,spin)
            for sign in ((1,) if wide else (-1,1)):
                base = free_inverse(ids,blocks,sign,coeff)
                # 自由全格的偏能量核正负各半，压缩逆的负正惯性各 518。
                for orient in (-1,1):
                    low_margin = min(low_margin,directions(base,orient,518))
                charges = range(1,15) if wide else ((15,16) if sign==1 else (16,))
                for zero in (48067,48068):
                    for charge in charges:
                        mat = assembled(base,defects[zero,charge])
                        if charge<16:
                            # H-zI 的压缩正维数 >=516，故整盒 n_- 至多比自由多二。
                            lower = directions(mat,1,516)
                        elif sign==1:
                            # 净三的上侧计数：H-zI 至少有 515 个 Schur 正方向。
                            lower = directions(mat,1,515)
                        else:
                            # 净三的下侧计数：H+zI 至少有 521 个 Schur 负方向。
                            lower = directions(mat,-1,521)
                        low_margin = min(low_margin,lower)
                print("中心质量、标量能量、该支已验证的单位荷幂",center,sign*energy,
                      list(charges),flush=True)
        assert low_margin>0
        print("所有整数合同最小余量",float(low_margin),"两钟各自稳定半宽",WIDTH,
              "全质量窗共同最小荷",16,flush=True)


if __name__ == "__main__":
    verify()
