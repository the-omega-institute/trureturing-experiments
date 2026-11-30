"""三次特征源逐个接到原壳的三站轨道，允许重站传播及固定输入相位。"""
from itertools import permutations
from pathlib import Path
from runpy import run_path

from flint import acb, arb

cubic = run_path(str(Path(__file__).with_name("ch39-prime-cubic-light-propagation.py")))
rot, inv, joint = cubic["rot"],cubic["inv"],cubic["joint"]
choices = list(permutations(range(3)))


def orbit_response(block, terms, dt, ratio):
    rows = []
    for dest in choices:
        background = (1-ratio)*sum(b*b*block[k,k].real for (_,_,b),k in zip(terms,dest))
        amplitude = arb(0)
        for i,(n,g,b) in enumerate(terms):
            for j,(m,f,a) in enumerate(terms[:i]):
                if m==n:
                    diff = abs(acb(0,dt*(g-f)).exp()-ratio)
                    amplitude += 2*abs(block[dest[i],dest[j]])*a*b*diff
        rows.append(background+amplitude)
    # 每个三维扇区至多有一个相干对，相位极值可以独立取到。
    return arb(max(v.lower() for v in rows)).union(max(v.upper() for v in rows))


def verify():
    model = inv["pair"]["charged"]["equal"]["shell"]()[0]
    sites = model["sites"]
    char = {pow(2,k,13):k%3 for k in range(12)}
    atoms = [[] for _ in range(3)]
    for axis in inv["band_table"](model):
        for band in axis:
            for n,(gap,b) in band.items():
                atoms[char[n%13]].append((n,gap,b))
    assert all(len(terms)==3 for terms in atoms)
    for c in (3,9):
        s = [(x+c*y+c*c*z)%13 for x,y,z in sites[:9]]
        q = [sum(point)%13 for point in sites[:9]]
        assert len(set(s))==6 and len(set(zip(q,s)))==9
        assert len(set(zip(q,[v**3%13 for v in s])))==3
    anchor = acb.zeta_zero(36).imag
    K = model["matrix"](0,model["phases"](acb.zeta_zero(35).imag))
    transfers = []
    for V in rot["sectors"](sites):
        for j in range(V.ncols()):
            assert all(V[i,j].is_zero() for i in (range(9,19) if j<3 else range(9)))
        transfers.append((V.conjugate().transpose()*K*V).inv()*arb("1.74"))
    lowest = {5457:6,6447:4,7975:6}
    for h,(_,s) in joint["gw"]["returns"]["expected_ratios"].items():
        ratio = 1/arb(s,arb(".000001"))**2
        dt = acb.zeta_zero(h).imag-anchor
        for depth in range(1,lowest[h]+1):
            blocks = [H**(2*depth) for H in transfers]
            values = [[orbit_response(B,terms,dt,ratio) for B in blocks] for terms in atoms]
            maxima = [sum(values[i][j] for i,j in enumerate(assign)) for assign in choices]
            if depth==lowest[h]:
                assert max(v.lower() for v in maxima)>0
            else:
                assert max(v.upper() for v in maxima)<0
        print(h,"三站轨道制备的最少逆传播次数",lowest[h],"达到时归一迹差最高值",
              max(v.lower() for v in maxima).str(6))


if __name__ == "__main__":
    verify()
