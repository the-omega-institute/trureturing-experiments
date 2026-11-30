"""单进程发现性扫描。完整格自由 Green 函数限制到一个连通的轴向方盒。"""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path
import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
STEPS = np.vstack((np.eye(4, dtype=int), -np.ones(4, dtype=int)))
SHAPES = ((3,3,2,2), (3,3,3,2), (3,3,3,3), (4,3,3,3), (4,4,3,3))


def clocks(index):
    gamma = acb.zeta_zero(index)
    assert gamma.real == arb(1)/2
    ref = (1-arb(244)/1734).acos()
    return tuple(gamma.imag*((1-arb(d)/1734).acos()-ref) for d in (724,804))


def addresses(x, direction, shape, rule):
    x, y, z, w = x
    if rule == "landau":
        return ((0,0), (x,0), (0,0), (0,z), (0,0))[direction]
    if rule == "symmetric":
        return ((-y,0), (x,0), (0,-w), (0,z), (0,0))[direction]
    if rule == "five":
        return ((-y,0), (x,0), (0,-w), (0,z), (y-x,w-z))[direction]
    raise ValueError(rule)


def geometry(shape):
    sites = np.array(list(product(*(range(n) for n in shape))))
    ids = {tuple(x): i for i, x in enumerate(sites)}
    edges = [(i, ids[tuple(x+step)], j) for i, x in enumerate(sites)
             for j, step in enumerate(STEPS) if tuple(x+step) in ids]
    return sites, edges


def free_model():
    transport = run_path(str(ROOT/"ch39-weyl-full-clock-endpoint.py"))["transport"]
    _, hoppings = transport(None)
    coeff = np.array([np.array(m.tolist(), dtype=complex)[::2,::2] for m in hoppings])
    g5 = np.diag([1,1,-1,-1])
    spin = np.array([g5, *(1j*(h-h.conj().T) for h in coeff)])
    grid = np.moveaxis(np.indices((13,)*4), 0, -1)*2*np.pi/13
    grid = np.concatenate((grid, -grid.sum(axis=-1, keepdims=True)), axis=-1)
    sines = np.sin(grid)
    scalar = 61/40-np.cos(grid).sum(axis=-1)
    denom = scalar**2+np.sum((sines-sines.mean(axis=-1, keepdims=True))**2, axis=-1)
    symbols = np.concatenate((scalar[..., None], sines), axis=-1)/denom[..., None]
    transformed = np.fft.ifftn(symbols, axes=(0,1,2,3))
    return np.einsum("...j,jab->...ab", transformed, spin), coeff


def negative_count(matrix):
    return int(np.count_nonzero(np.linalg.eigvalsh(matrix) < 0))


def base(green, sites):
    d = 4*len(sites)
    diff = sites[:,None]-sites[None,:]
    g = green[tuple(diff.transpose(2,0,1))].transpose(0,2,1,3).reshape(d,d)
    matrix = np.linalg.inv(g)
    return (matrix+matrix.conj().T)/2


def edge_plan(sites, edges, shape, rule):
    i, j, directions = np.array(edges).T
    labels = np.array([addresses(sites[x], v, shape, rule) for x, _, v in edges])
    rows = 4*i[:,None,None]+np.arange(4)[None,:,None]
    cols = 4*j[:,None,None]+np.arange(4)[None,None,:]
    return rows, cols, directions, labels


def evaluate(matrix, coeff, plan, angles):
    rows, cols, directions, labels = plan
    phases = np.exp(1j*(labels @ angles))
    change = coeff[directions]*(phases-1)[:,None,None]
    modified = matrix.copy()
    modified[rows,cols] += change
    modified[cols,rows] += change.conj()
    return negative_count(modified)-len(matrix)//2


def search():
    ctx.prec = 128
    green, coeff = free_model()
    heights = [tuple(float(v) for v in clocks(n)) for n in range(1,49)]
    for shape in SHAPES:
        sites, edges = geometry(shape)
        matrix = base(green, sites)
        assert negative_count(matrix) == len(matrix)//2
        for rule in ("landau", "symmetric", "five"):
            plan = edge_plan(sites, edges, shape, rule)
            counts = Counter()
            extremes = {}
            for n, (a,b) in enumerate(heights, 1):
                for orientation in (1,-1):
                    index = evaluate(matrix, coeff, plan, (a,orientation*b))
                    counts[index] += 1
                    extremes.setdefault(index,(n,orientation))
            print(shape, rule, sorted(counts.items()), extremes, flush=True)


def calibration():
    ctx.prec = 128
    green, coeff = free_model()
    shape = (4,4,3,3)
    sites, edges = geometry(shape)
    matrix = base(green, sites)
    assert negative_count(matrix) == len(matrix)//2
    plan = edge_plan(sites, edges, shape, "symmetric")
    a,b = (float(v) for v in clocks(37))
    for desc, angles, wanted in (("反向第二平面",(a,-b),3), ("同向两平面",(a,b),-3),
                                 ("只留第一钟",(a,0),0), ("只留第二钟",(0,-b),0)):
        observed = evaluate(matrix, coeff, plan, angles)
        assert observed == wanted
        print("第37枚浮点校准", desc, observed)


if __name__ == "__main__":
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scan", action="store_true", help="扫描五种方盒、三种链规则、两种取向与前48枚正零点")
    if parser.parse_args().scan:
        search()
    else:
        calibration()
