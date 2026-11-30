"""模十三最小三次特征为素数幂通道分扇区。零动量下检验参考壳的两次传播。"""
from itertools import permutations
from math import gcd, prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb

rot = run_path(str(Path(__file__).with_name("ch39-prime-source-rotation.py")))
native = rot["native"]
inv, joint = native["inv"],native["joint"]


def verify():
    model = inv["pair"]["charged"]["equal"]["shell"]()[0]
    table = inv["band_table"](model)
    groups = {}
    for axis in table:
        for band in axis:
            for n,term in band.items():
                groups.setdefault(n,[]).append(term)
    assert [q for q in range(2,13) if gcd(q,prod(groups))==1] == [5,7,11]
    assert 41%7 == 6
    tag = {pow(2,k,13):k%3 for k in range(12)}
    assert len(tag)==12
    sectors = [{} for _ in range(3)]
    for n,terms in groups.items():
        sectors[tag[n%13]][n] = terms
    assert all(sum(map(len,s.values()))==3 for s in sectors)
    H = model["matrix"](0,model["phases"](acb.zeta_zero(35).imag))
    energies = []
    for V in rot["sectors"](model["sites"]):
        eigs = (V.conjugate().transpose()*H*V).eig(algorithm="rump")
        assert all(z.imag.contains(0) and (0<z.real<11 or z.real>950000) for z in eigs)
        light = native["ordered"]([z.real for z in eigs if z.real<11])
        assert len(light)==3
        energies.append(light)
    anchor = acb.zeta_zero(36).imag
    normalizer = min(v[0].lower() for v in energies)
    for h,(_,s) in joint["gw"]["returns"]["expected_ratios"].items():
        ratio = 1/arb(s,arb(".000001"))**2
        dt = acb.zeta_zero(h).imag-anchor
        diffs = [native["difference_spectrum"](sector,dt,ratio) for sector in sectors]
        for perm in permutations(range(3)):
            for depth in (1,2):
                maximum,minimum = arb(0),arb(0)
                for i,j in enumerate(perm):
                    gains = [(normalizer/e)**(2*depth) for e in energies[j]]
                    maximum += sum(a*b for a,b in zip(gains,diffs[i]))
                    minimum += sum(a*b for a,b in zip(gains,reversed(diffs[i])))
                assert minimum<0 and ((maximum<0) if depth==1 else (maximum>0))
        print(h,"模13分扇区后六个重标号均一次不足、两次逐点可达")


if __name__ == "__main__":
    verify()
