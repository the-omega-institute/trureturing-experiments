"""先由两种已定高度规则预测后续十六个编号的一次局域汤川外源集合。"""
import csv
from hashlib import sha256
from io import StringIO
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

import numpy as np
from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
TABLE = ROOT/"ch39-yukawa-source-holdout16-predictions.tsv"
N = 13


def encode(points):
    return "|".join(",".join(str(x) for x in vector) for vector in sorted(set(points))) or "empty"


def source_set(higgs, fermions):
    return {tuple((f[i]-h[i]) % N for i in range(4)) for f in fermions for h in higgs}


def fermion_terms():
    sx = np.array([[0,1],[1,0]])
    sy = np.array([[0,-1j],[1j,0]])
    sz = np.diag([1,-1])
    gamma5 = np.diag([1,1,-1,-1])
    unit2 = np.eye(2)
    hops = []
    for j,(x,y,z) in enumerate(((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1),(0,0,0))):
        upper = (4 if j==4 else -1)*unit2/(2*np.sqrt(5))+0.5j*(x*sx+y*sy+z*sz)
        gamma = np.block([[np.zeros((2,2)),upper],[upper.conj().T,np.zeros((2,2))]])
        hops.append(gamma5@(gamma-np.eye(4))/2)
    return np.kron(gamma5,np.eye(2))*(61/40),hops


def fermions_at(t, words, a, b, indices, modes, phases, free, hops):
    links = []
    for w in words(t,a,b):
        c,x,y,z = (float(v.mid()) for v in w)
        links.append(np.array([[c+1j*z,y+1j*x],[-y+1j*x,c-1j*z]]))
    h = free[None,:,:]
    for j,(hop,link) in enumerate(zip(hops,links)):
        part = phases[indices[:,j],None,None]*np.kron(hop,link)[None,:,:]
        h = h+part+part.conj().transpose(0,2,1)
    values,basis = np.linalg.eigh(h)
    assert np.min(np.abs(values))>1e-9
    sign = (basis*np.sign(values)[:,None,:])@basis.conj().transpose(0,2,1)
    up = np.linalg.eigvalsh(2*(np.eye(4)+sign[:,:4,:4]))[:,0]
    down = np.linalg.eigvalsh(2*(np.eye(4)-sign[:,4:,4:]))[:,0]
    squares = np.minimum(up,down)
    first,second = np.argsort(squares)[:2]
    assert squares[second]-squares[first]>1e-9
    f = modes[first][0]
    return {f,tuple(-i % N for i in f)}


def predict():
    prior = run_path(str(ROOT/"ch39-higgs-prime-phase-holdout64.py"))
    words = run_path(str(ROOT/"ch39-holdout64-finite-prime-dyadic-ground.py"))["words"]
    prior["init"]()
    modes = prior["matter_label"].__globals__["MOMENTA"]
    indices = np.array([row for _,row in modes])
    phases = np.exp(2j*np.pi*np.arange(N)/N)
    free,hops = fermion_terms()
    reference = (1-arb(244)/1734).acos()
    a,b = [(1-arb(chord)/1734).acos()-reference for chord in (724,804)]
    buffer = StringIO()
    writer = csv.writer(buffer,delimiter="\t",lineterminator="\n")
    writer.writerow(("index","smooth_h","smooth_f","smooth_sources","leading_secant_h","leading_secant_f","leading_secant_sources"))
    for n in range(12157,12173):
        mid = prior["mid_height"](n)
        row = [n]
        for t in (mid,prior["first_correction"](n,mid)):
            label = prior["matter_label"](t)
            higgs = set() if label=="zero" else {tuple(map(int,k.split(","))) for k in label.split("|")}
            fermions = fermions_at(t,words,a,b,indices,modes,phases,free,hops)
            row.extend((encode(higgs),encode(fermions),encode(source_set(higgs,fermions))))
        writer.writerow(row)
    data = buffer.getvalue().encode()
    if TABLE.exists():
        assert data==TABLE.read_bytes()
    else:
        TABLE.write_bytes(data)
    print(len(data),"字节，预测表 SHA-256",sha256(data).hexdigest())


if __name__=="__main__":
    # 第一阶段只需要编号、平滑相位与有限和；两个辅助模块在加载时不读取数据。
    with patch.object(acb,"zeta_zero",side_effect=AssertionError), patch.object(acb,"zeta_zeros",side_effect=AssertionError):
        predict()
