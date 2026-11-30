"""三站循环参照与一条原壳边上的对称受控制备。"""
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import arb

cross = run_path(str(Path(__file__).with_name("ch39-shell-hubbard-rotation-crossing.py")))
geometry = cross["geometry"]


def verify():
    geometry["study"]["source"]["native"]["refresh_geometry"]()
    six = geometry["six"]
    grids = six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    probabilities = {37:[],43:[]}
    for grid in grids:
        perm = cross["rotation"](grid)
        assert perm[14]==14 and len({0,perm[0],perm[perm[0]]})==3
        for h in (35,36,37):
            H = geometry["normalized"](grid[0],h,grid[1])
            assert abs(H[14,0])>0
            n = H.nrows()
            vals,V = H.eig(right=True,algorithm="rump")
            low,next_low = sorted(range(n),key=lambda j:vals[j].real.mid())[:2]
            assert vals[low].real<vals[next_low].real
            v = [V[i,low] for i in range(n)]
            norm = sum(abs(x)**2 for x in v)
            char = sum(v[perm[i]].conjugate()*v[i] for i in range(n))/norm
            assert char.imag<arb("-.86") and v[14].contains(0)
            pi = [abs(x)**2/norm for x in v]
            assert all(x>0 for i,x in enumerate(pi) if i!=14)
            pi[0] = pi[14] = pi[0]/2
            prob = arb(factorial(n))
            for x in pi:
                prob *= x
            probabilities[n].append(prob)
    for n,values in probabilities.items():
        print("尺寸、共享边一次均分后的成功概率区间、任意单体控制上界",
              n,min(values).str(11),max(values).str(11),(arb(factorial(n))/n**n).str(11))


if __name__=="__main__":
    verify()
