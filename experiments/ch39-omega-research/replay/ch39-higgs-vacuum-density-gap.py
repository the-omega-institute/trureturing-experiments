"""用轨道对称的试探态、密度平方余项和第二谱隙认证连续质量窗的全局真空。"""
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb, ctx

folder = Path(__file__).parent
model = run_path(str(folder/"ch39-higgs-character-stationarity.py"))
shell, pump = model["shell"], model["pump"]
adjoint = model["adjoint"]


def trial(laplacian, mu, orbits):
    # 浮点迭代只提议试探态。随后逐轨道量化为高斯有理数，再作区间证明。
    m = np.array(laplacian.tolist(), dtype=complex)
    h = np.full(19,np.sqrt(float(mu)),dtype=complex)
    for _ in range(1500):
        gradient = m@h + (abs(h)**2-mu)*h
        if np.linalg.norm(gradient)<1e-10:
            break
        h -= gradient/(3*mu+40)
    out = acb_mat(19,1)
    for orbit in orbits:
        value = h[orbit].mean()
        exact = acb(round(value.real*10**10),round(value.imag*10**10))/10**10
        for i in orbit:
            out[i,0] = exact
    return out


def intervals(matrix, bases, orbits, mu):
    vector = trial(matrix,mu,orbits)
    density = [abs(z)**2 for z in vector]
    augmented = acb_mat(matrix)
    for i in range(19):
        augmented[i,i] += density[i]-mu
    spectrum = []
    for basis in bases:
        roots = (adjoint(basis)*augmented*basis).eig(algorithm="rump")
        assert all(z.imag.contains(0) for z in roots)
        spectrum.extend(z.real for z in roots)
    lows = sorted(z.lower() for z in spectrum)
    shift = arb("1e-8") - min(lows[0],arb(0))
    for i in range(19):
        augmented[i,i] += shift
    gap = lows[1]+shift
    cost = (adjoint(vector)*augmented*vector)[0,0].real
    # 中心 mu 的同一个对偶矩阵也适用于 mu+t，密度比较量仅增加 t。
    error = (2*cost+19*(shift+arb(1)/2)**2).sqrt()
    assert gap > error and gap > 0
    return (gap-error).lower()


def verify():
    ctx.prec = 192
    sites = shell["geo"]["sites"]
    rot = [sites.index((y,z,x)) for x,y,z in sites]
    orbits = [sorted({i,rot[i],rot[rot[i]]}) for i in range(19) if i==min(i,rot[i],rot[rot[i]])]
    bases = list(pump["rotation_bases"](shell))
    for n in (2346312,2346344,2346376,2346408):
        matrix = shell["laplacian"](3,acb.zeta_zero(n).imag)
        margins = [intervals(matrix,bases,orbits,mu) for mu in range(7,101)]
        print("零点编号、6.5 至 100.5 的最小严格谱隙余量",n,min(margins).str(10),flush=True)


if __name__ == "__main__":
    verify()
