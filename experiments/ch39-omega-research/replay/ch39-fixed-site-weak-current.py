"""任意固定外站上的标准带电弱流能否看见并分辨五个低内频共振。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb


def stationary_weights(modes, t, omega):
    short, sigma = modes(t)
    # 内侧 Gram 循环。各个已归一的 B f_k 是外侧奇异向量乘以 sigma_k。
    intensities = []
    for k, sv in enumerate(sigma):
        column = [sum(short[i,6+j]*omega**(k*j) for j in range(3))/arb(54).sqrt()
                  for i in range(6)]
        squares = [abs(a)**2 for a in column]
        assert sum(squares).overlaps(sv**2)
        intensities.append([v/sv**2 for v in squares])
    null = [1-sum(row[i] for row in intensities) for i in range(6)]
    return [arb(0),*sigma,*[-v for v in sigma]], [null,*[[v/2 for v in row] for row in intensities]]


def verify():
    root = Path(__file__).resolve().parent
    modes = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))["circle_modes"]()
    theta = run_path(str(root/"ch39-arc-relative-determinant.py"))["theta"]
    physical = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
    ckm = run_path(str(root/"ch39-flavour-symmetry-gap.py"))["ckm"]
    x = [arb(c)+arb(0,arb(w)) for c,w in zip(physical["CENTERS"],physical["WIDTHS"],strict=True)]
    v = acb_mat(ckm(*(a.sin() for a in x[6:9]),x[9]))
    up = x[:3]
    delta = arb(27830)
    gain_sq = delta/(up[2]**2-up[1]**2)
    pi, eps = arb.pi(), arb(".005")
    omega = acb(0,2*pi/3).exp()
    speed = theta(804)-theta(244)
    min_residue = (".1078",".00328",".000354",".000306",".0150")
    choices = ((11429,2,0),(11430,1,4),(11431,1,5),(11432,2,6),(11433,2,1))
    for (n,flavor,label), threshold in zip(choices,min_residue,strict=True):
        threshold = arb(threshold)
        lo = acb.zeta_zero(n).imag-eps
        for cell in range(32):
            t = (lo+eps*cell/16).union(lo+eps*(cell+1)/16)
            c, s = (pi*(t+arb(".5"))).cos(), (pi*(t+arb(".5"))).sin()
            levels, projections = stationary_weights(modes,t,omega)
            lam = levels[label]
            response_derivative = arb(2612342)/t**2 + arb(".02143") + 36000*(t**2+300**2)/((t-300)*(t+300))**2
            upper = (pi*(1-lam*c)+speed*abs(s))/s**2 + response_derivative
            spatial = label if label <= 3 else label-3
            assert all(a/upper > threshold for a in projections[spatial])
            for other in levels:
                assert (pi*(1-other*c)-speed*abs(s))/s**2 > 0
                assert (pi*(1-other*c)+speed*abs(s))/s**2+response_derivative < 60
            profile = (1/t).union(t/((t-300)*(t+300)))
            for j in range(3):
                if j == flavor:
                    difference = arb(0)
                elif {j,flavor} == {1,2}:
                    difference = delta if j == 2 else -delta
                else:
                    difference = gain_sq*(up[j]**2-up[flavor]**2)
                for k,other in enumerate(levels):
                    if (j,k) == (flavor,label):
                        continue
                    level_diff = arb(0) if k == label else other-lam
                    assert abs(level_diff/s-difference*profile) > arb(".000031")
        assert all(threshold*abs(v[flavor,j])**2 > arb(".00000052") for j in (1,2))
        print(n, "味标号",flavor,"六外站各自的结点留数大于",threshold.str(8))
    for j,low,high in ((1,".00188",".00197"),(2,"553","579")):
        relative = abs(v[j,2]/v[j,1])**2
        assert arb(low) < relative < arb(high)
        print("底标记/奇标记的留数比",j,relative.lower().str(10),relative.upper().str(10))


if __name__ == "__main__":
    verify()
