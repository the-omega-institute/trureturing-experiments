"""Bound all local moment changes between two identified actual zeros."""
import json
from pathlib import Path
from runpy import run_path
from flint import arb, arb_mat, ctx

HERE = Path(__file__).resolve().parent
geometry = run_path(str(HERE / "ch39-shell-clock-holonomy.py"))


def certificate():
    ctx.prec = 160
    coords, edges, _ = geometry["build"]()
    n = len(coords)
    angle = lambda d: (1-arb(d)/1734).acos()
    data = json.loads((HERE/"ch39-actual-zero-clock-neighbor.json").read_bytes())
    rows = {z["ordinal"]: z for z in data["candidates"]}
    nums = [data["reference"], data["nearest_other_ordinal"]]
    def height(n):
        lo,hi = rows[n]["height_ticks"]
        return (arb(lo)/data["enclosing_tick_denominator"]).union(arb(hi)/data["enclosing_tick_denominator"])
    h0,h1 = map(height,nums)
    delta = {chord: 2*abs(((angle(chord)-angle(244))*(h1-h0)/2).sin())
             for chord in (724,804)}
    second = (angle(724)-angle(804))*h1/(2*arb.pi())
    dr = (second-(second+arb(1)/2).floor())*10**9
    assert dr < arb("93.405") or dr > arb("93.423")
    out = []
    for t, error in ((17,"1e-16"),(21,"1e-20"),(25,"1e-24")):
        T = arb_mat(n,n)
        D = arb_mat(n,n)
        for i,j in edges:
            chord = 2*(867 - geometry["dot"](coords[i],coords[j]))
            v = t*(angle(chord)/angle(804)).sqrt()
            T[i,j] = v/v.sinh()
            if chord in (724,804):
                D[i,j] = delta[chord]*T[i,j]
        def row_bound(matrix):
            return max(sum(matrix[i,j] for j in range(n)).upper() for i in range(n))
        r,b = row_bound(T),row_bound(D)
        assert r<arb(1)/2
        C = arb_mat(n,n)
        power = arb_mat([[int(i==j) for j in range(n)] for i in range(n)])
        maxima = []
        for k in range(1,16):
            C = C*T + power*D
            power = power*T
            if k>=3:
                maxima.append(max(C[i,i].upper() for i in range(n)))
        tail = (16*b*r**15).upper()
        assert max(tail,*maxima)<arb(error)
        out.append(dict(t_at_least=t,allowed_absolute_error=error,
                        finite_order_upper=max(maxima).str(12),tail_upper=tail.str(12),
                        largest_row_sum=r.str(12)))
    return dict(sites=n,finite_orders=[3,15],tail_starts=16,
                ordinals=nums,second_signed_nanoturns=dr.str(16),
                individual_clock_chord_changes={d:z.str(12) for d,z in delta.items()},criteria=out)

if __name__ == "__main__":
    print(json.dumps(certificate(),indent=2))
