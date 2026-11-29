"""固定五链传播场的两个质量盒，检验四个其他格尺寸与标定格的曲率。"""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_series

source = run_path(str(Path(__file__).with_name("ch39-five-link-gaussian-torque.py")))
local = source["local"]


def link_jets(number=39):
    phases = local["shell"]["phases"](acb.zeta_zero(number).imag)
    a, b = phases[724], phases[804]
    c = local["axis"]
    d = (1-c*c).sqrt()
    eye = acb_mat([[1, 0], [0, 1]])
    x = acb_mat([[0, 1], [1, 0]])
    z = acb_mat([[1, 0], [0, -1]])
    zero = acb_mat(2, 2)
    u = [a.real*eye+acb(0,a.imag)*z, zero, zero]
    v = [b.real*eye+acb(0,b.imag)*(c*z+d*x), acb(0,b.imag)*(z-c/d*x),
         acb(0,-b.imag/(2*d**3))*x]
    def adjoint(jet):
        return [m.conjugate().transpose() for m in jet]
    def multiply(left, right):
        return [sum((left[j]*right[k-j] for j in range(k+1)), zero) for k in range(3)]
    w = multiply(multiply(multiply(v,u),adjoint(v)),adjoint(u))
    def pauli(jet):
        return [(m.trace().real/2, m[0,1].imag, m[0,1].real, m[0,0].imag) for m in jet]
    return [pauli(jet) for jet in (u,v,w)]


def background(length, number=39, two_moving=None):
    a, b, p, product, linear, _ = local["torque"](number)
    axis = local["axis"]
    c = arb_series([axis, 1],prec=3)
    phase = 2*arb.pi()/length
    first = (a.acos()-phase).cos()+b
    if two_moving is None:
        two_moving = length >= 16
    if not two_moving:
        best = first
    else:
        best = (a+b)*phase.cos()+phase.sin()*(2-a*a-b*b+2*abs(p)*c).sqrt()
    e = product*(1-c*c)
    radial = 2*best-3-2*e
    first_gain = 2*(first-a-b)
    center = p*axis*(1-(linear+4*first_gain-72*(1-axis**2)*product)/32)
    return (8*(1+2*(2-a*a-b*b))*e-32*e**2 - radial**2 +32*(p*c-center)**2)


def field_derivatives(length, number, masses, counts, second_order):
    cosine = [(2*j*arb.pi()/length).cos() for j in range(length)]
    sine = [(2*j*arb.pi()/length).sin() for j in range(length)]
    links = link_jets(number)
    slope = arb(0)
    curvature = arb(0)
    for i,j,k,t in product(range(length),repeat=4):
        fifth = (-i-j-k-t)%length
        co = [cosine[i]+cosine[k],cosine[j]+cosine[t],cosine[fifth]]
        si = [sine[i]-sine[k],sine[j]-sine[t],sine[fifth]]
        h = [(10 if r == 0 else 0)-2*sum(link[r][0]*val for link,val in zip(links,co))
             for r in range(3)]
        v = [[2*sum(link[r][m]*val for link,val in zip(links,si)) for m in (1,2,3)]
             for r in range(3)]
        dot = lambda u,w: sum(a*b for a,b in zip(u,w))
        v0 = dot(v[0],v[0])
        v1 = 2*dot(v[0],v[1])
        v2 = dot(v[1],v[1])+2*dot(v[0],v[2])
        for x, mult in zip(masses, counts):
            h0 = x+h[0]
            det = h0*h0-v0
            assert det > 0
            r = (2*h0*h[1]-v1)/det
            slope += mult*r
            if second_order:
                curvature += mult*(2*(h[1]**2+2*h0*h[2]-v2)/det-r**2)
    return slope/length**4, curvature/length**4


def verify():
    signs = {13: (".374", ".376"), 16: (".920", ".922"), 14: (".061", ".063"),
             15: (".119", ".121"), 17: (".057", ".059"), 20: (".201", ".203")}
    for length, (lo, hi) in signs.items():
        masses = [arb(".00145517", "1e-6"), arb(".22574054","1e-6")]
        slope, curvature = field_derivatives(length, 39, masses, (-12500,20000), length in (13,16))
        base = background(length)
        slope += base[1]
        curvature += 2*base[2]
        if length in (13,16):
            assert slope.contains(0) and arb(lo) < curvature < arb(hi)
            print(length, "驻点曲率", curvature.str(10),flush=True)
        else:
            assert arb(lo) < slope < arb(hi)
            print(length, "冻结后的总斜率", slope.str(10),flush=True)


if __name__ == "__main__":
    verify()
