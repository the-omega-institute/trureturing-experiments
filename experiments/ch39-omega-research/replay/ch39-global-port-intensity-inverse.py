"""用六对固定端口的零频传输强度、同站响应及行列式，在整张环面辨认两钟。"""
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, arb, arb_mat

fiber = run_path(str(Path(__file__).with_name("ch39-global-schur-two-reading-fibers.py")))
PAIRS = ((0,3), (0,5), (0,7), (0,8), (1,2), (1,8))
SITES = (0,1,6)


def observed_minors(s):
    det = s.det().real
    g = s.inv()
    single = [det*g[i,i].real for i in SITES]
    double = [det*(g[i,i].real*g[j,j].real-abs(g[i,j])**2) for i,j in PAIRS]
    return [det, *single, *double]


def suggest_decoder(functions):
    # 浮点只用于选择二次多项式。最终证书重新读取原矩阵并检查全部频率。
    constants, scales, spectra, bounds = [], [], [], []
    for terms, omitted, _ in functions:
        coeff = {(k,l):c for k,l,c in terms}
        zero_mode = coeff.pop((0,0), acb(0))
        constant = zero_mode.real.mid()
        scale = max(abs(v).upper() for v in coeff.values())
        constants.append(constant)
        scales.append(scale)
        spectra.append({g:complex(v/scale) for g,v in coeff.items()})
        bounds.append((abs(zero_mode-constant)+sum(abs(c) for c in coeff.values())+omitted)/scale)
    products = list(combinations_with_replacement(range(len(spectra)), 2))
    features = spectra.copy()
    for i,j in products:
        out = {}
        for (k,l),a in spectra[i].items():
            for (u,v),b in spectra[j].items():
                mode = (k+u,l+v)
                out[mode] = out.get(mode,0)+a*b
        features.append(out)
    modes = sorted({g for row in features for g in row if g[0]>0 or (g[0]==0 and g[1]>0)})
    coeff = np.array([[row.get(g,0) for g in modes] for row in features])
    weights = np.array([abs(k)+abs(l) for k,l in modes])
    design = np.concatenate((2*coeff.real*weights,-2*coeff.imag*weights), axis=1)
    target = np.zeros((4,2*len(modes)))
    for clock, mode in enumerate(((1,0),(0,1))):
        index = modes.index(mode)
        target[2*clock,index] = target[2*clock+1,index+len(modes)] = 1
    result = np.linalg.lstsq(design.T,target.T,rcond=1e-11)[0].T
    # 整数除以 2^32 固定证书所用的每一个系数。
    matrix = arb_mat([[arb(round(float(v)*2**32))/2**32 for v in row] for row in result])
    return constants, scales, products, matrix, max(v.upper() for v in bounds)


def verify():
    _, schur, _ = fiber["equal"]["shell"]()
    reference = {724:acb(1),804:acb(1)}
    baseline = observed_minors(schur(reference))
    functions = fiber["fourier"](schur, reference, sites=SITES, pairs=PAIRS)
    def read(z, w):
        observed = observed_minors(schur({724:z,804:w}))
        ratios = [a/b for a,b in zip(observed, baseline)]
        return [ratios[0]-1]+[v-ratios[0] for v in ratios[1:]]

    contraction, inverse_norm = certify_decoder(functions, read)
    assert contraction < arb(413)/1000
    assert inverse_norm < 258000


def certify_decoder(functions, read):
    constants, scales, products, matrix, max_input = suggest_decoder(functions)

    # 原行列式或主子式每角次数至多九，二次式的次数至多十八。
    n = 37
    roots = [acb(0,2*arb.pi()*i/n).exp() for i in range(n)]
    samples = []
    for z in roots:
        row = []
        for w in roots:
            readings = read(z, w)
            x = [(v-c)/s for v,c,s in zip(readings,constants,scales)]
            basis = x+[x[i]*x[j] for i,j in products]
            h = (matrix*arb_mat([[v] for v in basis])).entries()
            row.append((acb(h[0],h[1])-z, acb(h[2],h[3])-w))
        samples.append(row)

    bounds = []
    for clock in range(2):
        bound = arb(0)
        for k in range(-18,19):
            line = [sum(samples[i][j][clock]*roots[-i*k%n] for i in range(n))/n
                    for j in range(n)]
            for l in range(-18,19):
                c = sum(v*roots[-j*l%n] for j,v in enumerate(line))/n
                bound += (abs(k)+abs(l))*abs(c)
        bounds.append(bound.upper())
    contraction = max(bounds)
    print("二次读数减时钟的弦距离 Lipschitz 上界", [v.str(10) for v in bounds])
    if not contraction < 1:
        raise ValueError(f"误差变化上界 {contraction} 尚不足以辨认整个环面")
    row_norms = [sum(abs(matrix[i,j]) for j in range(matrix.ncols())) for i in range(4)]
    output_norm = max((a*a+b*b).sqrt().upper() for a,b in zip(row_norms[::2],row_norms[1::2]))
    inverse_norm = output_norm*max(arb(1),2*max_input)/(1-contraction)
    print("两组归一化读数之间的相位弦距离放大上界", inverse_norm.str(12))
    return contraction, inverse_norm


if __name__ == "__main__":
    verify()
