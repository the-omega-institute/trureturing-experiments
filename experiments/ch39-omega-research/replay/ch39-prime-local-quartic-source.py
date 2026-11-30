"""在九个原站点的局域正四次源上直接做共同高度窗平均。"""
from itertools import combinations_with_replacement, permutations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat

waves = run_path(str(Path(__file__).with_name("ch39-prime-cubic-coordinate-waves.py")))
joint, inv = waves["joint"],waves["inv"]


def orbit_powers(heights):
    m = inv["pair"]["charged"]["equal"]["shell"]()[0]
    table = inv["band_table"](m)
    tags = {pow(2,k,13):k%3 for k in range(12)}
    groups = [[] for _ in range(3)]
    for j,row in enumerate(table):
        for k,band in enumerate(row,1):
            for n,(g,b) in band.items():
                groups[tags[n%13]].append(((724 if j==0 else 804,k,n),g,b))
    terms = [v for group in groups for v in group]
    sites = m["sites"][:9]
    labels = [(sum(x)%13,(x[0]+3*x[1]+9*x[2])**3%13) for x in sites]
    orbits = [tuple(i for i,v in enumerate(labels) if v==q) for q in sorted(set(labels))]
    assert list(map(len,orbits))==[3,3,3]
    bases = [acb_mat([[V[i,j] for j in range(3)] for i in range(9)])
             for V in waves["ports"]["rot"]["sectors"](m["sites"])]
    pairs = list(combinations_with_replacement(range(9),2))
    gaps = [terms[a][1]+terms[b][1] for a,b in pairs]
    kernel = acb_mat([[waves["window_overlap"](g-f) for f in gaps] for g in gaps])
    roots = [acb(0,2*arb.pi()*k/13).exp() for k in range(13)]
    clocks = {h:[acb(0,acb.zeta_zero(h).imag*g).exp() for g in gaps] for h in heights}
    for perm in permutations(range(3)):
        cols = []
        for V,group in zip(bases,groups):
            grid = acb_mat([[roots[sum(x[i]*label[perm[i]] for i in range(3))%13]
                             for label,_,_ in group] for x in sites])
            J = V*waves["polar"](waves["dag"](V)*grid)
            cols.extend([[J[i,j]*b for i in range(9)] for j,(_,_,b) in enumerate(group)])
        squared = [[(1 if a==b else 2)*cols[a][i]*cols[b][i] for a,b in pairs] for i in range(9)]
        powers = {}
        for h,phases in clocks.items():
            rays = acb_mat([[z*t for z,t in zip(row,phases)] for row in squared])
            moment = rays*kernel*waves["dag"](rays)
            powers[h] = [sum(moment[i,i].real for i in orbit) for orbit in orbits]
            assert all(v>0 for v in powers[h])
        yield perm,powers


def verify():
    ratios = joint["gw"]["returns"]["expected_ratios"]
    heights = joint["heights"]
    rates = {h:arb(ratios[h][1],arb(".000001"))**2 if h in ratios else arb(1) for h in heights}
    signs = (-1,-1,1,1)
    unit = arb_mat([[1] for _ in signs])
    for perm,values in orbit_powers(heights):
        parity = sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])%2
        active = (1649,2183,5457,7975) if parity else (36,2183,5457,6447)
        rows = {h:[r*v/base for v,base in zip(values[h],values[36])] for h,r in rates.items()}
        basis = arb_mat([rows[h]+[s] for h,s in zip(active,signs)])
        coeff = basis.solve(unit).entries()
        weights,err = coeff[:3],coeff[3]
        assert all(v>0 for v in weights)
        y = basis.transpose().solve(arb_mat([[0],[0],[0],[1]])).entries()
        assert all(s*v>0 for s,v in zip(signs,y))
        assert all(abs(sum(a*b for a,b in zip(row,weights))-1)<err for h,row in rows.items()
                   if h not in active)
        lo,hi = (".09655",".09664") if parity else (".10575",".10584")
        assert arb(lo)<err<arb(hi)
        print(perm,"三轨道正局域四次势的最优最坏误差",err.str(7))


if __name__ == "__main__":
    verify()
