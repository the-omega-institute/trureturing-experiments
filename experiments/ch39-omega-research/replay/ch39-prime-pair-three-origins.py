"""三个有限素数相位原点将冻结四次干涉的全部非恒定项消去。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat

quartic = run_path(str(Path(__file__).with_name("ch39-prime-pair-quartic-source.py")))
primes = (2,3,17,41,43,67)


def phase_labels(atoms,assign):
    result = []
    for atom in atoms:
        value = 0
        for p,k in zip(primes,assign):
            while atom%p==0:
                atom //= p
                value += k
        assert atom==1
        result.append(value)
    return [result[a]+result[b]-result[c]-result[d] for a,b,c,d,_ in quartic["recipes"]]


def verify():
    inv = quartic["inv"]
    model = inv["pair"]["charged"]["equal"]["shell"]()[0]
    atoms = [n for axis in inv["band_table"](model) for band in axis for n in band]
    assert all(not all(d%2 for d in phase_labels(atoms,v)) for v in product(range(2),repeat=6))
    changes = phase_labels(atoms,(0,0,0,1,2,2))
    assert all(d%3 for d in changes)
    terms,coeff = quartic["fit"]()
    mean = sum(coeff.entries())
    assert arb(".6919")<mean<arb(".6921")
    for h,ratio in ((36,arb(1)),(5457,arb(".913603",arb(".000001"))**2)):
        T = acb.zeta_zero(h).imag
        rotations = []
        for step in range(3):
            row = [1+c*(f*T+k-2*arb.pi()*step*d/3).cos() for (f,c,k),d in zip(terms,changes)]
            rotations.append(ratio*(arb_mat([row])*coeff)[0,0])
        assert (sum(rotations)/3).overlaps(mean*ratio)
        if h==36:
            assert arb(".2057")<rotations[1]<arb(".2060") and arb(".8701")<rotations[2]<arb(".8705")
        else:
            assert arb(".3827")<rotations[1]<arb(".3831") and arb(".3498")<rotations[2]<arb(".3502")
        print(h,"保持双壳钟不动，三个算术相位原点的平方速度比",[v.str(5) for v in rotations])


if __name__ == "__main__":
    verify()
