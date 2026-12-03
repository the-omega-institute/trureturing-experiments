"""Use a finite prime-two phase displacement to recover the reference vacuum energy."""
from pathlib import Path
import argparse
import json
from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(path.read_bytes())


def interval(data):
    return arb(data[0]).union(arb(data[1]))


def ends(value):
    return [value.lower().str(18), value.upper().str(18)]


def certificate(source):
    ctx.prec = 192
    signed = load(HERE / "ch39-signed-prime-two-top-window.json")
    gauge = load(HERE / "ch39-gauge-parameter-response.json")
    top = load(HERE / "ch39-prime-two-top-uniqueness.json")
    data = load(HERE / "ch39-outer-four-form-stable-crossing.json")
    ordinal = signed["ordinal"]
    record = load(source / "ch39-outer-actual-zero-exact-gauge.json")["actual_zeros"][str(ordinal)]["arithmetic"]
    assert record["strip_counts"] == [ordinal - 1, ordinal]
    lo, hi = (arb(str(m))*arb(2)**e for m, e in record["height_dyadics"])
    turn = 2*arb.pi()
    offset = arb(200)/10**9
    d = arb(data["angle_nanoturns"])/10**9
    temp = arb(29)/21
    strength = arb(1)/20000000
    phase = arb(2).log()*lo.union(hi) + turn*arb(0).union(offset)
    amp = acb(-2*(arb.pi()*d).sin()**2, (turn*d).sin())/(temp*strength)
    omega = acb(-arb(1)/2, arb(3).sqrt()/2)
    arms = [amp*acb(0,phase).exp()*a for a in (1,omega,omega.conjugate())]
    k = [a.real for a in arms]
    v = [(acb(0,turn)*a).real for a in arms]
    w = [n*z.exp() for n,z in zip((7,6,6),k)]
    mean_v = sum(q*z for q,z in zip(w,v))/sum(w)
    cov = sum(w[i]*w[j]*(v[i]-v[j])*(k[i]-k[j]) for i,j in ((0,1),(0,2),(1,2)))/sum(w)**2
    negative_force = offset*temp*strength**2*(11*mean_v+cov)
    assert negative_force > 0
    energy_ref = arb("5e-16")
    old_stiffness = interval(signed["radial_second"])
    s = arb(gauge["matched_top_per_log_scale_lower"]).union(arb(gauge["matched_top_per_log_scale_upper"]))
    top_ref = arb(top["reference_top_lower"]).union(arb(top["reference_top_upper"]))
    x_box = arb(0).union(arb("1e-5"))
    # H' = -6 exp(4x) expm1(8x), so H'(x)<0 at every displaced root.
    negative_Hxx = 72*(12*x_box).exp()-24*(4*x_box).exp()
    assert negative_Hxx > 0
    def root_bounds(energy):
        stiffness = old_stiffness+(energy_ref-energy)*negative_Hxx
        assert stiffness > 0
        x = negative_force/stiffness
        assert x_box.contains(x) and x>0
        return x,stiffness
    x_ref,_ = root_bounds(energy_ref)
    x_zero,_ = root_bounds(arb(0))
    whole,stiffness = root_bounds((-energy_ref).union(energy_ref))
    increment_ref = s*x_ref
    increment_zero = s*x_zero
    assert top_ref+increment_ref < arb(".86213")
    gap = increment_ref.lower()-increment_zero.upper()
    eps_two = gap/4
    eps_one = (gap-(top_ref.upper()-top_ref.lower()))/2
    gain = stiffness/(s*6*(4*whole).exp()*(8*whole).expm1())
    assert eps_two>arb("1e-6") and eps_one>arb("2e-6") and gain>0
    return dict(ordinal=ordinal,offset_nanoturns=200,energy_reference="5e-16",
                energy_interval_for_inverse=["-5e-16","5e-16"],minus_force_at_displaced_origin=ends(negative_force),
                scale_old=ends(x_ref),scale_zero=ends(x_zero),scale_all=ends(whole),
                top_increment_old=ends(increment_ref),top_increment_zero=ends(increment_zero),
                observed_y_zero_upper=(top_ref+increment_zero).upper().str(18),
                observed_y_old_lower=(top_ref+increment_ref).lower().str(18),
                gap_lower=gap.lower().str(18),sufficient_per_read_error_two=eps_two.lower().str(18),
                sufficient_per_read_error_one=eps_one.lower().str(18),d_energy_per_top=ends(gain))


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--source",type=Path,default=HERE)
    print(json.dumps(certificate(parser.parse_args().source),indent=2))
