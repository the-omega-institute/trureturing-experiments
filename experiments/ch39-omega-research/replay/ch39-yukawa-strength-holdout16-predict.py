"""由编号和两种固定的高度规则预报单个 H 通道的总平方投影强度。"""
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
FIRST, LAST = 12173, 12188
TABLE = ROOT/"ch39-yukawa-strength-holdout16-predictions.tsv"
N = 13
PAULI = np.array([[[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]])
METHODS = ("smooth", "leading_secant")


def global_projections(t, geometry, words, rates, modes, indices, phases):
    quaternions = np.array([[float(z.mid()) for z in row] for row in words(t,*rates)])
    waves = phases[indices]
    scalar = waves.real @ quaternions[:,0]
    axes = waves.imag @ quaternions[:,1:]
    norms = np.linalg.norm(axes,axis=1)
    higgs_peak = scalar+norms
    m = max(0.0, float(max(higgs_peak)-4))
    h_ids = np.flatnonzero(higgs_peak >= max(higgs_peak)-2e-13)

    free,hops = geometry
    wilson = free[None,:,:]
    for j,(hop,(c,x,y,z)) in enumerate(zip(hops,quaternions)):
        link = c*np.eye(2)+1j*np.einsum('i,ijk->jk',(x,y,z),PAULI)
        part = waves[:,j,None,None]*np.kron(hop,link)[None,:,:]
        wilson = wilson+part+part.conj().transpose(0,2,1)
    kernel_eigen,basis = np.linalg.eigh(wilson)
    assert np.min(np.abs(kernel_eigen))>1e-9
    sign_up = (basis[:,:4,:]*np.sign(kernel_eigen)[:,None,:]) @ basis[:,:4,:].conj().transpose(0,2,1)
    eigen,vec = np.linalg.eigh(2*(np.eye(4)+sign_up))
    bottom = eigen[:,0].min()
    f_ids = np.flatnonzero(eigen[:,0] <= bottom+2e-13)

    mass, dimension = 0.0, 0
    for i in h_ids:
        multiplicity = 1 if modes[i]==(0,0,0,0) else 2
        if norms[i]<2e-13:
            color,rank = np.eye(2),2
        else:
            color = (np.eye(2)-np.einsum('i,ijk->jk',axes[i]/norms[i],PAULI))/2
            rank = 1
        dimension += multiplicity*rank
        if i in f_ids:
            frame = vec[i][:,eigen[i] <= bottom+2e-13]
            target = frame @ frame.conj().T
            mass += multiplicity*np.trace(target @ np.kron(np.eye(2),color)).real
    value = m*mass/dimension
    if value and value < 1e-10:
        raise ArithmeticError("共享动量的微小重叠须按精确投影复核")
    return value


def predict():
    ctx.prec = 192
    prior = run_path(str(ROOT/"ch39-higgs-prime-phase-holdout64.py"))
    words = run_path(str(ROOT/"ch39-holdout64-finite-prime-dyadic-ground.py"))["words"]
    geometry = run_path(str(ROOT/"ch39-yukawa-source-holdout16-predict.py"))["fermion_terms"]()
    reference = (1-arb(244)/1734).acos()
    rates = [(1-arb(chord)/1734).acos()-reference for chord in (724,804)]
    modes = [k for k in product(range(N),repeat=4) if k<=tuple(-j%N for j in k)]
    indices = np.array([(*k,-sum(k)%N) for k in modes])
    phases = np.exp(2j*np.pi*np.arange(N)/N)
    assert len(modes)==14281

    buffer = StringIO()
    writer = csv.writer(buffer,delimiter="\t",lineterminator="\n")
    writer.writerow(["index",*(m+suffix for m in METHODS for suffix in ("_J","_positive"))])
    for n in range(FIRST,LAST+1):
        mid = prior["mid_height"](n)
        row = [n]
        for t in (mid,prior["first_correction"](n,mid)):
            value = global_projections(t,geometry,words,rates,modes,indices,phases)
            row.extend((format(value,".8f"), int(value>0)))
        writer.writerow(row)
    data = buffer.getvalue().encode()
    if TABLE.exists():
        assert data==TABLE.read_bytes()
    else:
        TABLE.write_bytes(data)
    print(sha256(data).hexdigest())


if __name__=="__main__":
    with patch.object(acb,"zeta_zero",side_effect=AssertionError), \
         patch.object(acb,"zeta_zeros",side_effect=AssertionError), \
         patch.object(arb,"zeta_nzeros",side_effect=AssertionError):
        predict()
