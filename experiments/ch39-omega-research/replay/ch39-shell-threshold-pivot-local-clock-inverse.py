"""十九站对数行列式与单站 Schur 枢轴在两个失例的双钟邻域上能否恢复两相位。"""
import csv
from fractions import Fraction
from hashlib import sha256
from io import StringIO
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat, ctx


shell = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))


def jacobian(alpha, beta):
    phases = {724: acb(0,alpha).exp(), 804: acb(0,beta).exp()}
    matrix = shell["matrix"](0,phases)
    assert matrix.det().real > 0
    inverse = matrix.inv()
    assert inverse[0,0].real > 0
    jac = arb_mat(2,2)
    for column, chord in enumerate((724,804)):
        derivative = acb_mat(19,19)
        for i,j,d,_ in shell["edges"]:
            if d == chord:
                derivative[i,j] = acb(0,1)*matrix[i,j]
                derivative[j,i] = derivative[i,j].conjugate()
        product = inverse*derivative
        values = (product.trace(),(product*inverse)[0,0]/inverse[0,0]**2)
        for row,z in enumerate(values):
            assert z.imag.contains(0)
            jac[row,column] = z.real
    return jac


def norm_max(mat):
    return max(sum(abs(mat[i,j]) for j in range(mat.ncols())).upper()
               for i in range(mat.nrows()))


def verify():
    ctx.prec = 192
    radius = arb(1)/2**20
    table = Path(__file__).with_name("ch39-yukawa-strength-holdout16-results.tsv").read_bytes()
    assert sha256(table).hexdigest() == "ee89a141ba60bd45ab482a531a8e6553846f8bd73cef9038f1cd2e75ebececcf"
    truth = {int(row["index"]): row for row in csv.DictReader(StringIO(table.decode()), delimiter="\t")}
    for n, limit, stability in ((12177, ".000310", 44), (12182, ".01112", 814)):
        lo, hi = (Fraction(truth[n][key]) for key in ("height_lo", "height_hi"))
        t = (arb(lo.numerator)/lo.denominator).union(arb(hi.numerator)/hi.denominator)
        centers = [(shell[key]*t).mid() for key in ("a","b")]
        assert all(abs(c-shell[k]*t)<radius/100 for c,k in zip(centers,("a","b")))
        mid = jacobian(*centers)
        pre = mid.inv()
        pre = arb_mat([[pre[i,j].mid() for j in range(2)] for i in range(2)])
        assert not pre.det().contains(0)
        box = [c+arb(0,radius) for c in centers]
        derivative = jacobian(*box)
        defect = norm_max(arb_mat([[1,0],[0,1]])-pre*derivative)
        assert defect < arb(limit)
        lipschitz = norm_max(pre)/(1-defect)
        assert lipschitz < stability
        print(n,"相位盒半径、预条件缺陷、逆 Lipschitz 常数上界",
              radius.str(8),defect.str(10),lipschitz.upper().str(12),flush=True)


if __name__ == "__main__":
    verify()
