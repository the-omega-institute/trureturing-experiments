"""荷三希格斯在实际第 36 枚零点上的共同局部四次势。"""
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb

native = run_path(str(Path(__file__).with_name("ch39-native-color-masses.py")))
six = native["six"]
finite = six["spectrum"].__globals__["finite"]


def operator(grid, charge):
    k,m = finite["pencil"](grid[0],36,grid[1])
    model = finite["pencil"].__globals__["model"]
    for i,v in enumerate(model["V"]):
        k[i,i] -= v
    for i in range(k.nrows()):
        for j in range(i):
            if not k[i,j].is_zero():
                magnitude = abs(k[i,j])
                k[i,j] = -magnitude*(-k[i,j]/magnitude)**charge
                k[j,i] = k[i,j].conjugate()
    return k, m


def approximate(k, m, coupling):
    # 原站与中继的惯性相差数个量级，以最低本征态作自洽迭代。
    root = np.sqrt(m)
    h = k/root[:,None]/root[None,:]
    diagonal = np.ones(len(m))
    for step in range(100):
        _, v = np.linalg.eigh(h+coupling*np.diag(diagonal))
        trial = v[:,0]*np.sqrt(sum(m))/root
        density = abs(trial)**2
        diagonal += (density-diagonal)*min(.4,1.5/(1+coupling))
    return trial


def certified_trial(k, mass, trial):
    v = acb_mat([[acb(float(z.real),float(z.imag))] for z in trial])
    total = sum(mass)
    norm = sum(m*abs(a)**2 for m,a in zip(mass,v.entries()))
    v = v*(total/norm).sqrt()
    density = [abs(z)**2 for z in v.entries()]
    energy = (v.conjugate().transpose()*k*v)[0,0].real
    return density, energy


def certify_interval(k, mass, trial, left, right, eps):
    density, energy = certified_trial(k,mass,trial)
    total = sum(mass)
    quartic = sum(m*r*r for m,r in zip(mass,density))
    for coupling in (left,right):
        tangent = acb_mat(k)
        for i,r in enumerate(density):
            tangent[i,i] += coupling*mass[i]*r
        for j in range(9):
            assert mass[j] == 1 and density[j] > eps
            tangent[j,j] += 8
            floor = (energy+coupling*quartic+8*eps-coupling*(density[j]-eps)**2/2+arb(".1"))/total
            assert finite["negative_inertia"](tangent,mass,floor) == 0, (left,right,j)
            tangent[j,j] -= 8


def verify():
    native["refresh_geometry"]()
    grids = six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    eps = arb(".15")
    endpoints = (0,2,5,10,20,40,80,160,256,512)
    for g in grids:
        k,mass = operator(g,3)
        assert sum(mass) < arb("19.01") and arb("1.01")*arb("12.5")+sum(mass)*arb(".22")/eps < 41
        numeric = np.array(k.tolist(),dtype=complex)
        weights = np.array([float(m) for m in mass])
        for left,right in zip(endpoints,endpoints[1:]):
            trial = approximate(numeric,weights,(left+right)/2)
            certify_interval(k,mass,trial,left,right,eps)
        # 增大四次系数后，一个等幅试探场即可压过含小密度站点的剖面。
        trial = approximate(numeric,weights,0)
        phases = [acb(float(z.real),float(z.imag)) for z in trial]
        unit = acb_mat([[z/abs(z)] for z in phases])
        energy = (unit.conjugate().transpose()*k*unit)[0,0].real
        assert energy < 512*(1-eps)**2/2
    print("网格数、有限系数区间数、每一区间内排除的小密度轻站",len(grids),len(endpoints)-1,9)


if __name__ == "__main__":
    verify()
