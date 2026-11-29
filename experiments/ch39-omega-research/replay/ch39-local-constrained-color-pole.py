"""在本征轻核约束下，原极点单位势作用于三色平行传输的行列式相位。"""
from pathlib import Path
from runpy import run_path
from flint import acb, acb_mat, arb, ctx

native = run_path(str(Path(__file__).with_name("ch39-majorana-native-edge-frame.py")))


def verify():
    ctx.prec = 160
    shell = native["shell"]
    pole = shell["soft"]["pole"]
    first = acb.zeta_zero(2346312).imag
    last = acb.zeta_zero(2346344).imag
    count = 2048
    width = (last-first)/count
    first_derivative, second_derivative = arb("11.2"), arb("44.53")
    projector_second = 8*first_derivative**2/9 + 2*second_derivative/3
    error = projector_second*(last-first)**3/(24*count**2)
    intervals = {-9: (".7358", ".7476"), 4: (".8012", ".8129"), 5: (".7679", ".7796")}
    for q, (lower, upper) in intervals.items():
        value = arb(0)
        for j in range(count):
            h = first + (arb(j)+arb(1)/2)*width
            frame = native["boundary_embedding"](shell["laplacian"](q, h))
            row = acb_mat([[frame[pole, k] for k in range(3)]])
            metric = frame.conjugate().transpose()*frame
            value += (row*metric.solve(row.conjugate().transpose()))[0,0].real
        angle = value*width + arb(0, error.upper())
        assert arb(lower) < angle < arb(upper)
        print(q, angle.lower().str(12), angle.upper().str(12))


if __name__ == "__main__":
    verify()
