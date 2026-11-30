"""按原细分壳的边刚度耦合交换，使满占据反对称态成为唯一基态。"""
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb_mat, arb

geometry = run_path(str(Path(__file__).with_name("ch39-rh-color-upper-density.py")))


def verify():
    geometry["study"]["source"]["native"]["refresh_geometry"]()
    six, finite = geometry["six"], geometry["finite"]
    grids = six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    gaps = []
    ticks = 10**8
    for scale,far in grids:
        K,mass = finite["pencil"](scale,35,far)
        n = len(mass)
        L = acb_mat(n,n)
        for i in range(n):
            for j in range(i):
                w = abs(K[i,j])
                L[i,j] = L[j,i] = -w
                L[i,i] += w
                L[j,j] += w
        center = np.linalg.eigvalsh(np.array(L.tolist(),dtype=complex))[1]/2
        integer = int(np.floor(ticks*center))
        lower = arb(integer)/ticks
        upper = arb(integer+1)/ticks
        assert finite["negative_inertia"](L,[1]*n,2*lower)==1
        assert finite["negative_inertia"](L,[1]*n,2*upper)>=2
        gaps.append((n,lower,upper))
    for n in (43,37):
        rows = [(lo,hi) for size,lo,hi in gaps if size==n]
        minimum,maximum = min(lo for lo,_ in rows),max(hi for _,hi in rows)
        beta = int(np.ceil((n*np.log(n)+12*np.log(10))/float(minimum)))
        excited = (n**n-1)*(-arb(beta)*minimum).exp()
        assert excited < arb("1e-12")
        print("站数、网格交换隙全包围、逆温、激发概率上界",
              n,minimum.str(13),maximum.str(13),beta,excited.str(10))


if __name__=="__main__":
    verify()
