"""用第九枚实际零点上的色荷见证，界定全部联合最优制备的支撑。"""
from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

shell = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))


def verify():
    ctx.prec = 448
    heights = [z.imag for z in acb.zeta_zeros(1,36)]
    degree = Counter(i for u,v,_,_ in shell["geo"]["edges"] for i in (u,v))
    keep = sorted(set(range(19))-set(shell["boundary_sites"]()))
    pole = shell["soft"]["pole"]
    gap = (arb(3267)/3268).sqrt()/817
    weights = [(gap if i==pole else arb(18-degree[i])).sqrt() for i in keep]
    unit = acb_mat([[int(i==j) for j in keep] for i in keep])
    def norm(r):
        return sum(k*k for k in r)
    cap = 1024
    min_high = 3*cap**2//2
    ticks = 2**40
    low_at = {j:(0,0,0) for j in (1,26,27,33)}
    low_at.update({j:(-1,0,1) for j in (11,14,32,36)})
    low_at[9] = (-3,-1,4)
    bases = [low_at.get(j,(-1,-1,2)) for j in range(1,37)]
    assert sum(map(norm,bases[:14]))==90
    base = bases[8]
    n = -3706622427351586928122
    witness = (base[0]+n,base[1],base[2]-n)
    ceilings = []
    for j,h in enumerate(heights,1):
        def square(q):
            lap = shell["laplacian"](q,h)
            block = acb_mat([[w*lap[i,k] for k in range(19)] for i,w in zip(keep,weights,strict=True)])
            return unit+block*block.conjugate().transpose()

        @cache
        def score_one(q):
            det = square(q).det()
            assert det.real>0 and det.imag.contains(0)
            return det.real.log()

        def score(r):
            return sum(score_one(abs(y+s*k)) for k in r for y,s in ((1,1),(1,1),(-4,-1),(2,-1)))
        base = bases[j-1]
        ref = score(base)
        gram = square(0)
        width = 12*sum(gram[i,i].real.log() for i in range(16))-ref
        assert width/(min_high-norm(base)) < arb(1)/10000
        ceilings.append((norm(base),width))
        weights_up = {}
        for k in range(1-cap,cap):
            value = 2*score_one(abs(1+k))+score_one(abs(4+k))+score_one(abs(2-k))
            weights_up[k] = int((ticks*value.upper()).ceil().unique_fmpz())
        floor = int((ticks*ref.lower()).floor().unique_fmpz())
        count = 0
        for x in range(1-cap,1):
            for y in range(max(x,1-cap-x),-x//2+1):
                z = -x-y
                if (x,y,z)==base:
                    continue
                loss = floor-weights_up[x]-weights_up[y]-weights_up[z]
                assert 10000*loss>ticks*max(0,norm(base)-x*x-y*y-z*z)
                count += 1
        assert count == 524287
        if j==9:
            gain = score(witness)-ref
            assert arb(".01044756")<gain<arb(".01044758")
            slope = gain/(norm(witness)-norm(base))
    bounds = [(d+width/slope).upper() for d,width in ceilings]
    assert slope>arb("3.80214e-46") and max(bounds[:14])<arb("3.616e46")
    assert max(bounds)<arb("4e46")
    assert (arb(30)*8192/(min_high-26))*2 < arb(".32")
    print("逐高度枚举的非基准型数、见证得分增益、乘子下界、前十四与前三十六枚的统一平方范数上界",
          count,gain.str(13),slope.str(13),max(bounds[:14]).str(13),max(bounds).str(13))


if __name__=="__main__":
    verify()
