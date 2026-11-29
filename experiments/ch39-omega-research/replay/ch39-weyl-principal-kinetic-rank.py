"""两枚实际零点闭窗中，三色轻核对十九站动能权重的区间秩证书。"""
from pathlib import Path
from runpy import run_path
from flint import acb, acb_mat, arb, arb_mat, ctx

ctx.prec = 160
replay = run_path(
    str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py"))
)
boundary = replay["boundary_sites"]()
assert boundary == [8, 7, 6]
interior = [i for i in range(19) if i not in boundary]

def rows_at(height):
    rows = []
    for q in (-9, 4, 5):
        L = replay["laplacian"](q, height)
        H = acb_mat([[L[i, j] for j in interior] for i in interior])
        K = acb_mat([[L[i, b] for b in boundary] for i in interior])
        T = -H.solve(K)
        J = [[T[interior.index(i), a] if i in interior
              else acb(int(i == boundary[a])) for a in range(3)]
             for i in range(19)]
        rows.extend([[abs(J[i][a])**2 for i in range(19)] for a in range(3)])
        for a, b in ((0, 1), (0, 2), (1, 2)):
            entries = [J[i][a].conjugate()*J[i][b] for i in range(19)]
            rows.extend([[v.real for v in entries], [v.imag for v in entries]])
    return rows

def norm_bound(matrix):
    return max(sum(abs(matrix[i, j]).upper() for j in range(19)).upper()
               for i in range(19))

subsets = {
    2346312: [11, 9, 10, 16, 17, 3, 0, 6, 23, 15, 26, 24, 13, 14, 2, 1, 12, 8, 18],
    2346314: [11, 9, 10, 12, 20, 13, 3, 14, 25, 26, 8, 18, 6, 5, 7, 4, 15, 19, 16],
}
identity = arb_mat([[int(i == j) for j in range(19)] for i in range(19)])
pieces = 4096

for n, subset in subsets.items():
    height = acb.zeta_zero(n).imag

    def minor(h):
        rows = rows_at(h)
        return arb_mat([rows[k] for k in subset])

    def endpoint(k):
        return height + arb(2*k - pieces)/(200*pieces)

    for start in range(0, pieces, 8):
        C = minor(endpoint(start + 4)).inv()
        assert norm_bound(C) < arb(200000)
        for k in range(start, start + 8):
            window = endpoint(k).union(endpoint(k + 1))
            assert norm_bound(C*minor(window) - identity) < arb(".5"), (n, k)
    print(n, "verified")
