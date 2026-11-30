"""只取前三枚正零点与四个有理窗心，定点读数同时识别原轴角和两级校准。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

here = Path(__file__).resolve().parent
raw = run_path(str(here/"ch39-uncentered-wilson-raw-zero-control.py"))


def verify():
    ctx.prec = 192
    a,b = raw["native"]["shell"]["a"], raw["native"]["shell"]["b"]
    shape = 1-arb(8741547)/12563572
    centers = [arb(i) for i in (0,128,256,512)]
    exact = [acb.zeta_zero(n).imag for n in (1,2,3)]
    rows = raw["raw_rows"](exact,centers,a,b)
    generated = [3*(p*shape+q*shape**2)+m/7-1 for _,m,p,q in rows]
    data_bits, height_bits = 40, 40
    data_codes = [int((z*2**data_bits+arb(1)/2).floor().unique_fmpz()) for z in generated]
    height_codes = [int((t*2**height_bits+arb(1)/2).floor().unique_fmpz()) for t in exact]
    assert data_codes == [18800471937635,8991405531222,96499946455,-1099486784646]
    for z,k in zip(generated,data_codes):
        assert abs(z*2**data_bits-k) < arb(1)/2
    for t,k in zip(exact,height_codes):
        assert abs(t*2**height_bits-k) < arb(1)/2
    # 从此只给各整数码及量化误差，不给真角、增益、偏置和零点的额外小数。
    ordinates = [arb(k,arb(1)/2)/2**height_bits for k in height_codes]
    y = arb_mat([[arb(k,arb(1)/2)/2**data_bits] for k in data_codes])
    B = arb_mat(raw["raw_rows"](ordinates,centers,a,b))
    preconditioner = arb_mat([[B[i,j].mid() for j in range(4)] for i in range(4)]).inv()
    x0 = preconditioner*arb_mat([[z.mid()] for z in y.entries()])
    unit = arb_mat([[int(i==j) for j in range(4)] for i in range(4)])
    E = unit-preconditioner*B
    contraction = max(sum(abs(E[i,j]) for j in range(4)).upper() for i in range(4))
    residual = preconditioner*(y-B*x0)
    delta = max(abs(z).upper() for z in residual.entries())/(1-contraction)
    assert contraction < arb(".000003")
    x = x0+arb_mat([[arb(0,delta.upper())] for _ in range(4)])
    angle = x[3,0]/x[2,0]
    gain = x[2,0]/angle
    assert abs(angle-shape)<arb(".0000024") and abs(gain-3)<arb(".00004")
    assert abs(x[0,0]+1)<arb(".000003") and abs(x[1,0]-arb(1)/7)<arb(".000003")
    print("三个高度码、四个规范读数码",height_codes,data_codes)
    print("全部格中可行角与生成角的平方正弦误差、增益误差",
          abs(angle-shape).upper().str(12),abs(gain-3).upper().str(12))


if __name__ == "__main__":
    verify()
