"""四次静态上型传播后，十九站共同源的第七逆矩。"""
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat, fmpq

here = Path(__file__).parent
station = run_path(str(here/"ch39-kinetic-station-preparations.py"))
ball, pair = station["ball"],station["pair"]


def inverse_moment(model, height, charge, order):
    phases = model["phases"](acb.zeta_zero(height).imag)
    return phase_inverse_moment(model, phases, charge, order)


def phase_inverse_moment(model, phases, charge, order):
    size = len(model["V"])
    initial = station["stiffness"](model,phases,charge).inv()
    coefficients, inverse = [],[initial]
    for n in range(1,order+1):
        value = acb_mat(size,size)
        if n==1:
            for i in range(size):
                value[i,i] = 1
        common = fmpq.bernoulli(2*n)/factorial(2*n)
        on, off = 2**(2*n)*common,2*(1-2**(2*n-1))*common
        for i,j,d,u in model["edges"]:
            power = (model["rho"]*model["theta"](d))**n
            value[i,i] += on*power
            value[j,j] += on*power
            value[i,j] = -off*power*(u*phases.get(d,1))**charge
            value[j,i] = value[i,j].conjugate()
        coefficients.append(value)
        inverse.append(-initial*sum((c*v for c,v in zip(coefficients,reversed(inverse))),acb_mat(size,size)))
    return (-1)**order*inverse[-1]


def source_system(heights,scales):
    rows = pair["matched_rows"](heights,refine=True,radius_text="1e-12")
    forces,slopes = zip(*(ball["radial_force_and_slope"](parts) for _,parts in rows))
    model = pair["charged"]["equal"]["shell"]()[0]
    size = 12
    moments = []
    for h,d in zip(heights,scales):
        full = inverse_moment(model,h,-4,6)
        moments.append(acb_mat([[d*full[i,j] for j in range(size)] for i in range(size)]))
    inverse = sum(moments,acb_mat(size,size)).inv()
    products = [M*inverse for M in moments]
    response = arb_mat([[(left*right).trace().real for right in products] for left in products])
    target = arb_mat([[d*a*a*(1+5*w)**16/25] for d,a,(w,_) in zip(scales,forces,rows)])
    for (w,_),a,r in zip(rows,forces,slopes):
        assert -40*a/(1+5*w)-r>arb(".012")
    return model,inverse,products,response,target


def fit():
    heights = (1342,36,1138,1649,2183,236)
    scales = (49600,51442,54132,58783,66424,78125)
    model,inverse,products,response,target = source_system(heights,scales)
    weights = response.solve(target)
    assert all(v>0 for v in weights.entries()), weights
    return model,inverse,products,weights


def verify():
    _,_,_,weights = fit()
    print("十二站的单一正源密度、四次静态上型传播与同一弧长一次势使六处严格局部稳定",
          [v.str(6) for v in weights.entries()],flush=True)


if __name__=="__main__":
    verify()
