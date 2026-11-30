"""前九谐波中相同素数幂的所有正二次相干读数。十一处平方谱力误差的上下证书。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

power = run_path(str(Path(__file__).with_name("ch39-prime-band-power-minimax.py")))
inv, joint = power["inv"], power["joint"]
dot = power["dot"]


def equal_gain(table, base_rate):
    groups = {}
    for axis in table:
        for band in axis:
            for atom,term in band.items():
                groups.setdefault(atom,[]).append(term)
    constant = sum(b*b for terms in groups.values() for _,b in terms)
    variation = sum(2*terms[0][1]*terms[1][1] for terms in groups.values() if len(terms)==2)
    contrast = variation/constant
    ceiling = (1+contrast)/(1-contrast)
    assert arb(".012302")<contrast<arb(".012304")
    assert 1-base_rate*ceiling > arb(".144")
    def intensity(h):
        T = acb.zeta_zero(h).imag
        return sum(abs(sum(b*acb(0,T*gap).exp() for gap,b in terms))**2
                   for terms in groups.values())
    deficit = 1-base_rate*intensity(5457)/intensity(36)
    assert arb(".14836")<deficit<arb(".14839")
    print("显式公式原幅度的总对比度、同相叠加在5457的平方谱力缺额",
          contrast.str(8),deficit.str(7))


def verify():
    model = inv["pair"]["charged"]["equal"]["shell"]()[0]
    table = inv["band_table"](model)
    dimensions = {}
    for axis in table:
        for band in axis:
            for atom in band:
                dimensions[atom] = dimensions.get(atom,0)+1
    assert {n:k for n,k in dimensions.items() if k>1} == {27:2,41:2}
    rows = []
    ratios = joint["gw"]["returns"]["expected_ratios"]
    for h in joint["heights"]:
        T = acb.zeta_zero(h).imag
        row = []
        for atom,j,k in ((27,8,7),(41,9,8)):
            a,b = table[0][j-1][atom],table[1][k-1][atom]
            row.append(acb(0,T*(a[0]-b[0])).exp())
        rate = arb(ratios[h][1],arb(".000001"))**2 if h in ratios else arb(1)
        rows.append((h,rate,*row))
    den = 10**9
    c1,c2 = arb(566218511)/den,arb(509410177)/den
    u,v = acb(415683305,384461682)/den,acb(-345494097,-374342825)/den
    assert abs(u)<c1 and abs(v)<c2
    upper = max(abs(rate*(c1+c2+dot(u,U)+dot(v,V))-1).upper() for _,rate,U,V in rows)
    coeff = {36:231213918,1138:-52207599,236:-185929426,5457:278131506,6447:-252517552}
    weights = [coeff.get(h,0)-400 for h,_,_,_ in rows]
    scalar = sum(y*rate for y,(_,rate,_,_) in zip(weights,rows))
    for k in (2,3):
        response = sum(y*row[1]*row[k] for y,row in zip(weights,rows))
        assert scalar+abs(response)<0
    lower = arb(sum(weights))/sum(map(abs,weights))
    assert arb(".01868")<lower<upper<arb(".01870")
    print("共同27与41相干读数的十一处最优最坏误差下、上界",lower.str(8),upper.str(8))
    equal_gain(table,arb(ratios[5457][1],arb(".000001"))**2)


if __name__ == "__main__":
    verify()
