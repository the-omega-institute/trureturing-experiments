"""Check the exact atom budgets for the three-head positive-copy table."""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, arb_series, ctx


def ordinal_inputs(directory):
    ordinal = run_path(str(directory / "ch39-xi-common-ordinal.py"))
    family = run_path(str(directory / "ch39-six-of-seven-arrival-times.py"))
    ctx.prec, ctx.cap = 192, 3
    xi = family["xi"](arb_series([arb(1)/2, 1], prec=3))
    mass = xi[2]/xi[0]
    heights = [z.imag for z in acb.zeta_zeros(1, 300)]
    weights = [1/(mass*h*h) for h in heights]
    assert heights[-1] > 500
    lm,le = ordinal["counting_terms"](arb(500))
    hm,he = ordinal["counting_terms"](arb(1000))
    dyadic_lower = hm-lm-le-he
    ids = [1,34,37,164,238]
    clock = family["clock"]
    rows = [[arb(1)]*len(ids)]
    for j in (1,2,3):
        rows.append([(2*clock(6*j,heights[i-1])+3*clock(8*j,heights[i-1]))/5 for i in ids])
    rows.append([1,0,0,0,0])
    rhs = [1,*family["reference_clocks"]()[:3],arb(".0000002334412251219702")]
    w = arb_mat(rows).solve(arb_mat([[v] for v in rhs])).entries()
    return weights, w, dyadic_lower


def certify(directory):
    weights, five, dyadic_lower = ordinal_inputs(directory)
    for rate,first in ((arb(2)/5,26),(4-(arb(66)/5).sqrt(),32)):
        for cells in range(2,first+1):
            target = rate/cells
            assert weights[-1] < target
            assert all(w < target or w > target for w in weights)
            heavy = [w for w in weights if w > target]
            light = 1-sum(heavy)
            if cells == first:
                assert light < rate
                print("first exclusion",cells,"available atom mass",light.str(15))
                break
            assert light > rate
            slots = [target for _ in range(cells)] + [light-rate]
            for w in weights[len(heavy):]:
                j = max(range(len(slots)),key=lambda j:float(slots[j]))
                assert slots[j] >= w
                slots[j] -= w
            assert dyadic_lower > 4*len(slots)

    sums = sorted([sum(group,arb(0)) for k in range(6) for group in combinations(five,k)],key=float)
    assert len(sums)==32 and all(v-u>arb(".00000023344") for u,v in zip(sums,sums[1:]))
    # On two cells a nontrivial odd-moment construction matches exactly three reads.
    a,b,c = five[0]+five[1]+five[3],five[4],five[2]
    def bias(z):
        return (c*z-a)/b
    def third(z):
        return a+b*bias(z)**3-c*z**3
    z0,z1=arb(".99"),arb(1)
    assert third(z0)>0 and third(z1)<0
    assert -1<bias(z0)<bias(z1)<1
    assert a+c*z0**2>arb(2)/5>4-(arb(66)/5).sqrt()
    print("five-ordinal preparation: all subset masses distinct")


if __name__=="__main__":
    certify(Path(__file__).resolve().parent)
