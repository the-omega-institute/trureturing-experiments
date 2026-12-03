"""Three exact radii identify all three bare powers; certify the top separation of a null pair."""
from pathlib import Path
from fractions import Fraction
import json
from flint import arb,ctx

HERE=Path(__file__).resolve().parent


def load(name):
    return json.loads((HERE/name).read_bytes())


def interval(values):
    return arb(values[0]).union(arb(values[1]))


def ends(value):
    return [value.lower().str(17),value.upper().str(17)]

def local_energy_weights(offsets):
    """Weights on normalized force at t=1+offset, with reference t=1."""
    weights=[]
    for i, node in enumerate(offsets):
        left,right=[v for j,v in enumerate(offsets) if j!=i]
        weights.append((1+3*(left+right)/2+3*left*right) /
                       (12*(node-left)*(node-right)))
    return weights


def certificate():
    ctx.prec=192
    signed=load("ch39-signed-prime-two-top-window.json")
    finite=load("ch39-finite-phase-vacuum-energy.json")
    gauge=load("ch39-gauge-parameter-response.json")
    top=load("ch39-prime-two-top-uniqueness.json")
    plus=interval(finite["scale_old"])
    minus=-arb("1e-6")*interval(signed["radial_response"])
    box=arb("-1e-5").union(arb("1e-5"))
    k_old=interval(signed["radial_second"])
    s=arb(gauge["matched_top_per_log_scale_lower"]).union(arb(gauge["matched_top_per_log_scale_upper"]))
    top0=arb(top["reference_top_lower"]).union(arb(top["reference_top_upper"]))
    u1=(4*plus).expm1()
    t1=1+u1
    coeff=-24*arb("5e-16")/(3*t1-1)
    def perturbation(x):
        u=(4*x).expm1()
        t=1+u
        force=coeff*t*u*(u-u1)
        curvature=4*coeff*t*(u*(u-u1)+t*(2*u-u1))
        return force,curvature
    max_force,dk=perturbation(box)
    k_new=k_old+dk
    margin=arb("1e-5")-max(abs(minus).upper(),plus.upper())
    assert margin>0 and k_new>0 and k_old.lower()*margin>abs(max_force)
    force,_=perturbation(minus)
    assert force<0
    displacement=-force/k_new
    assert box.contains(minus+displacement)
    dy=s*displacement
    assert arb("7.5e-10")<dy<arb("8e-10")
    assert top0+s*minus>arb(".86198") and top0+s*(minus+displacement)<arb(".86213")
    # The error norm here is on the three normalized forces at exact nodes.
    weights=local_energy_weights([arb(0),u1,(4*minus).expm1()])
    amplification=sum(abs(w) for w in weights)
    assert weights[0]<0 and weights[1]>0 and weights[2]>0
    # Verify the three rational moments and the exceptional two-node rule.
    rational_nodes=[Fraction(1),Fraction(7,6),Fraction(11,12)]
    rational_weights=local_energy_weights([t-1 for t in rational_nodes])
    for k in range(3):
        moment=Fraction(1,4*(k+1))
        assert sum(w*t**k for w,t in zip(rational_weights,rational_nodes))==moment
        assert (Fraction(1)+3*Fraction(1,3)**k)/16==moment
    return dict(ordinal=signed["ordinal"],local_powers=[4,8,12],equal_top_offsets_nanoturns=[0,200],
                third_offset_nanoturns=-1000,reference_energy_old="5e-16",reference_energy_new="0",
                coefficient=ends(coeff),plus_scale=ends(plus),minus_scale_old=ends(minus),
                new_radial_stiffness=ends(k_new),third_scale_shift=ends(displacement),
                third_top_shift=ends(dy),per_read_overlap_threshold=ends(dy/2),
                normalized_force_energy_weights=[ends(w) for w in weights],
                fixed_node_force_error_amplification=ends(amplification))


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
