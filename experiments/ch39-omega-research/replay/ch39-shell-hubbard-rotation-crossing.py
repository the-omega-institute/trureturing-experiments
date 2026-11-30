"""真实零点的三循环特征强迫有限排斥基态交叉，并禁止保对称闭系制备。"""
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import arb

geometry = run_path(str(Path(__file__).with_name("ch39-rh-color-upper-density.py")))
model = geometry["model"]


def rotation(grid):
    scale,far = grid
    base = [model["sites"].index((y,z,x)) for x,y,z in model["sites"]]
    chains = {}
    size = 19
    for i,j,d,_ in model["edges"]:
        count = len(geometry["finite"]["steps"](scale,d,d in far))-1
        chains[i,j] = [i,*range(size,size+count),j]
        size += count
    perm = base+[None]*(size-19)
    for (i,j),chain in chains.items():
        a,b = base[i],base[j]
        if len(chain)>2:
            assert a<b
        dest = chains[a,b] if a<b else chains[b,a][::-1]
        for x,y in zip(chain[1:-1],dest[1:-1],strict=True):
            perm[x]=y
    assert sorted(perm)==list(range(size)) and all(perm[perm[perm[i]]]==i for i in range(size))
    return perm


def verify():
    geometry["study"]["source"]["native"]["refresh_geometry"]()
    six = geometry["six"]
    grids = six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    weak, windows, passing = [], [], []
    for grid in grids:
        perm = rotation(grid)
        n = len(perm)
        assert n%3==1 and perm[14]==14
        for h in (35,36,37,38,39):
            H = geometry["normalized"](grid[0],h,grid[1])
            assert max(abs(H[i,j]-H[perm[i],perm[j]]) for i in range(n) for j in range(n)) < arb("1e-65")
            vals,V = H.eig(right=True,algorithm="rump")
            first,second = sorted(range(n),key=lambda j:vals[j].real.mid())[:2]
            low,high = vals[first].real,vals[second].real
            assert high>low>0
            v = [V[i,first] for i in range(n)]
            norm = sum(abs(x)**2 for x in v)
            pi = [abs(x)**2/norm for x in v]
            char = sum(v[perm[i]].conjugate()*v[i] for i in range(n))/norm
            if h<=37:
                assert char.imag < -arb(".86")
                expected_pairs = arb(n*(n-1))/2*sum(x*x for x in pi)
                weak.append((high-low)/expected_pairs)
            else:
                assert char.real > arb(".99") and all(x>0 for x in pi)
                probability = arb(factorial(n))
                for x in pi:
                    probability *= x
                passing.append(probability)
            if h==36:
                G = H.inv()
                eta = sum(2*abs(H[i,j])*(G[i,i].real*G[j,j].real).sqrt()
                          for i,j in geometry["clock_links"](grid))/1000
                windows.append((1-eta)*high-(1+eta)*low)
    print("第35至37枚保持弱排斥基态扇区的共同下界、36号相窗最低隙",
          min(weak).str(11),min(windows).str(11))
    print("第38和39枚零排斥时单占据概率范围",
          min(passing).str(9),max(passing).str(9))
    assert min(weak)>arb(".0017312") and min(windows)>arb(".07126")
    assert min(passing)>arb("5.85e-213") and max(passing)<arb("5.83e-182")


if __name__=="__main__":
    verify()
