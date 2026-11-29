"""原十九站荷一自旋输运与双钟弱输运的完整高斯行列式在原角的导数。"""

from math import factorial
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_poly, ctx

shell = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
size = 38


def matrices(number, *, site_potential=True):
    # 在证书精度重新取球面自旋和钟角；站点势为有理数。
    radius = shell["R"]
    def theta(chord):
        return (1-arb(chord)/(2*radius)).acos()
    height = acb.zeta_zero(number).imag
    alpha, beta = [height*(theta(chord) - theta(244)) for chord in (724, 804)]
    axis = (arb(8741547)/12563572).sqrt()
    transverse = (1-axis*axis).sqrt()
    eye = acb_mat([[1, 0], [0, 1]])
    z = acb_mat([[1, 0], [0, -1]])
    x = acb_mat([[0, 1], [1, 0]])
    u = alpha.cos()*eye + acb(0, alpha.sin())*z
    v = beta.cos()*eye + acb(0, beta.sin())*(axis*z + transverse*x)
    dv = acb(0, beta.sin())*(z - axis/transverse*x)
    ddv = -acb(0, beta.sin())*x/(transverse**3)
    k, dk, ddk = [acb_mat(size, size) for _ in range(3)]
    for site, point in enumerate(shell["sites"] if site_potential else ()):
        total = sum(point)
        potential = 20000*(total-35)*(total-49)**2 - 6 - arb(2)*(total-35)/7
        for color in range(2):
            k[2*site+color, 2*site+color] = potential
    for i, j, chord, _ in shell["edges"]:
        spin = shell["unit"](i, j)*(-1 if chord == 200 else 1)
        transport = {724: u, 804: v}.get(chord, eye)
        blocks = [(k, transport)]
        if chord == 804:
            blocks.extend([(dk, dv), (ddk, ddv)])
        for color in range(2):
            k[2*i+color, 2*i+color] += 1
            k[2*j+color, 2*j+color] += 1
        for matrix, block in blocks:
            for row in range(2):
                for col in range(2):
                    irow, jcol = 2*i+row, 2*j+col
                    value = -spin*block[row, col]
                    matrix[irow, jcol] = value
                    matrix[jcol, irow] = value.conjugate()
    return k, dk, ddk


def interpolate(values):
    # 整数节点的前向差分，逐级累加为单项式系数。
    result, falling = arb_poly([]), arb_poly([1])
    for degree in range(len(values)):
        result += falling * (values[0]/factorial(degree))
        falling *= arb_poly([-degree, 1])
        values = [b-a for a, b in zip(values, values[1:])]
    return result


def polynomials(number, *, site_potential=True):
    k, dk, ddk = matrices(number, site_potential=site_potential)
    values, derivatives, seconds = [], [], []
    for mass in range(size+1):
        shifted = acb_mat(k)
        for i in range(size):
            shifted[i, i] += mass
        det = shifted.det()
        values.append(det.real)
        if mass > size-3:
            continue
        inverse = shifted.inv()
        first = inverse * dk
        trace = first.trace()
        derivatives.append((det*trace).real)
        if mass <= size-4:
            second = (inverse*ddk).trace() - (first*first).trace() + trace*trace
            seconds.append((det*second).real)
    return tuple(interpolate(v) for v in (values, derivatives, seconds))


def verify():
    ctx.prec = 1792
    for number in (39, 87, 88):
        det, d, dd = polynomials(number)
        curv = d*d-det*dd
        sign = -1 if number == 87 else 1
        decay = sign*(d*det.derivative() - d.derivative()*det)
        for poly, degree in [(det, 38), (sign*d, 35), (curv, 72), (decay, 72)]:
            assert poly.degree() == degree
            assert all(entry > 0 for entry in poly.coeffs())
        slope = d[0]/det[0]
        second = dd[0]/det[0] - slope*slope
        if number == 39:
            assert arb(".02624465") < slope < arb(".02624466")
            assert 2*slope < arb(".06707410") and 3*slope > arb(".06707412")
        print(number, "零质量处的一阶和二阶角响应", slope.str(14), second.str(14))



if __name__ == "__main__":
    verify()
