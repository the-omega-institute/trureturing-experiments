"""固定偶荷相位时的五种复标量静态高斯自由能及实际高度的反例。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

decade = run_path(str(Path(__file__).with_name("ch39-charged-unification-decade.py")))
charged = decade["charged"]
q = charged["q"]
inertia = run_path(str(Path(__file__).with_name("ch39-refined-first-mass.py")))["negative_inertia"]


def free_energy(model, phases):
    result = arb(0)
    for k, multiplicity in zip(charged["charges"], (6,3,1,3,2)):
        A = acb_mat(19,19)
        for i, value in enumerate(model["V"]):
            A[i,i] = value
        for i,j,d,u in model["edges"]:
            A[i,i] += 1
            A[j,j] += 1
            A[i,j] = -(u*phases.get(d,1))**k
            A[j,i] = A[i,j].conjugate()
        assert inertia(A, [arb(1)]*19, arb(0)) == 0
        result += multiplicity*A.det().real.log()
    return result


def verify():
    model, _, _ = decade["equal"]["shell"]()
    def phase(h):
        return model["phases"](acb.zeta_zero(h).imag)
    anchor = phase(36)
    baseline = free_energy(model,anchor)
    differences = {}
    for s,t in ((1,1),(1,-1),(-1,1),(-1,-1)):
        h = free_energy(model,{724:s*anchor[724],804:t*anchor[804]})-baseline
        differences[s,t] = h
    assert q("1.0466") < differences[-1,-1] < q("1.0468")
    assert q("2.7999") < differences[-1,1] < differences[1,-1] < q("2.8025")
    ref = charged["spectra"](model,35)
    for h in (200,315):
        current = charged["spectra"](model,h)
        tables = [r+12*t for r,t in zip(ref,current)]
        excluded, contained = decade["classify"](tables,None)
        assert excluded and not contained
    diff = {h:free_energy(model,phase(h))-baseline for h in (200,236,315)}
    assert q("-1.949") < diff[315] < q("-1.948")
    assert q("2.58") < diff[200] < q("2.59")
    assert q("3.35") < diff[236] < q("3.36")
    print("相对第36枚的自由能", {h:v.str(12) for h,v in diff.items()})


if __name__ == "__main__":
    verify()
