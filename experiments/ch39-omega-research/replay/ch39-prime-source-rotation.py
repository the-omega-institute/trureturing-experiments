"""九个素数幂振幅等距接入九个参考轻态时，坐标三循环所需的乘法特征。"""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb

here = Path(__file__).parent
native = run_path(str(here/"ch39-prime-source-light-propagation.py"))
sectors = run_path(str(here/"ch39-three-tower-phase-continuation.py"))["sectors"]


def verify():
    inv = native["inv"]
    model = inv["pair"]["charged"]["equal"]["shell"]()[0]
    sites = model["sites"]
    rotate = [sites.index((y,z,x)) for x,y,z in sites]
    M = model["matrix"](0,model["phases"](acb.zeta_zero(35).imag))
    assert all((M[i,j]-M[rotate[i],rotate[j]]).contains(0) for i,j in product(range(19),repeat=2))
    counts = []
    for basis in sectors(sites):
        eigs = (basis.conjugate().transpose()*M*basis).eig(algorithm="rump")
        assert all(z.imag.contains(0) and (0<z.real<11 or z.real>950000) for z in eigs)
        counts.append(sum(z.real<11 for z in eigs))
    assert counts == [3,3,3]
    atoms = [(j,k,n) for j,row in enumerate(inv["band_table"](model)) for k,band in enumerate(row,1)
             for n in band]
    primes = (2,17,41,43,67)
    def label(n, charges):
        if n==27:
            return 0
        if n in (4,8):
            return (2 if n==4 else 3)*charges[2]
        return charges[n]
    minimum = {}
    single,full = [],[]
    for axes in product(range(3),repeat=2):
        for values in product(range(3),repeat=len(primes)):
            charges = dict(zip(primes,values))
            reps = [(k*axes[j]-label(n,charges))%3 for j,k,n in atoms]
            if [reps.count(k) for k in range(3)]!=counts:
                continue
            support = {p for p,v in charges.items() if v}
            survives = tuple(len({t for t,(_,_,n) in zip(reps,atoms) if n==a})==1 for a in (27,41))
            minimum[survives] = min(minimum.get(survives,len(primes)),len(support))
            if len(support)==1:
                single.append((axes,*support))
            if all(survives):
                full.append((axes,tuple(p for p in primes if p in support)))
    assert minimum == {(True,True):5,(False,False):2,(False,True):3,(True,False):1}
    assert len(single)==6 and Counter(p for _,p in single)=={2:2,17:2,67:2}
    assert len(full)==8 and set(full)=={((0,0),primes)}
    print("参考壳各扇区轻态",counts,"平衡通道保留(27,41)时的最少有效素数特征",minimum)
    print("保留两个相干项的赋值数",len(full),"只用一个非零素数特征的赋值数",len(single))


if __name__ == "__main__":
    verify()
