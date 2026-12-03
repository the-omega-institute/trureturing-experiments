"""Certify that one local-moment record fits the whole phase torus."""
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
    out = []
    for t, error in ((22,"1e-16"),(26,"1e-20"),(30,"1e-24")):
        T = arb_mat(n,n)
        D = arb_mat(n,n)
        for i,j in edges:
            chord = 2*(867 - geometry["dot"](coords[i],coords[j]))
            v = t*(angle(chord)/angle(804)).sqrt()
            T[i,j] = v/v.sinh()
            if chord in (724,804):
                D[i,j] = 2*T[i,j]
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
                common_observation="moments at U=V=1 at the same propagation scale",criteria=out)

if __name__ == "__main__":
    print(json.dumps(certificate(),indent=2))
