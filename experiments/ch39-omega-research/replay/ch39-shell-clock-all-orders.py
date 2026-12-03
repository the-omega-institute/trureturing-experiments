"""Uniform outward-rounded bounds for all local powers of the unnormalised hopping matrix."""
from pathlib import Path
from runpy import run_path
from flint import arb, arb_mat, ctx
import json

HERE = Path(__file__).resolve().parent
geometry = run_path(str(HERE / "ch39-shell-clock-holonomy.py"))


def certificate():
    ctx.prec = 160
    ref = json.loads((HERE / "ch39-shell-clock-noise-floor.json").read_bytes())
    coords, edges, _ = geometry["build"]()
    n = len(coords)
    angle = lambda d: (1-arb(d)/1734).acos()
    delta = 2*arb.pi() / (125*10**9)
    results = []
    for case in ref["indistinguishability"]:
        t = case["t_at_least"]
        epsilon = arb(case["independent_absolute_error"])
        T = arb_mat(n,n)
        B = arb_mat(n,n)
        for i,j in edges:
            d = 2*(867 - geometry["dot"](coords[i],coords[j]))
            v = t*(angle(d)/angle(804)).sqrt()
            T[i,j] = v/v.sinh()
            if d == 804:
                B[i,j] = T[i,j]
        def row_bound(matrix):
            return max(sum(matrix[i,j] for j in range(n)).upper() for i in range(n))
        r, b = row_bound(T), row_bound(B)
        assert r < arb(3)/5
        K = 32
        power = arb_mat([[int(i==j) for j in range(n)] for i in range(n)])
        tagged = arb_mat(n,n)
        maxima = []
        for k in range(1,K):
            tagged = tagged*T + power*B
            power = power*T
            if k >= 3:
                maxima.append(max((delta*tagged[i,i]).upper() for i in range(n)))
        tail = (delta*K*b*r**(K-1)).upper()
        bound = max(*maxima,tail)
        assert bound < 2*epsilon
        results.append(dict(t_at_least=t,absolute_error=case["independent_absolute_error"],
                            row_sum_bound=r.str(12),marked_row_sum_bound=b.str(12),
                            finite_orders=[3,K-1],finite_upper=max(maxima).str(12),
                            tail_begins=K,tail_upper=tail.str(12),
                            upper_over_all_orders=bound.str(12)))
    return dict(ordinal=ref["ordinal"],original_nanoturns=ref["original_nanoturns"],
                outside_nanoturns=ref["outside_nanoturns"],results=results)


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
