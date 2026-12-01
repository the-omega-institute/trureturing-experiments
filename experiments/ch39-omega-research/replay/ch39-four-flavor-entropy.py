"""Relative entropy and maximal acceptance rate for the four calibrated CKM windows."""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_series, ctx

base = run_path(str(Path(__file__).with_name("ch39-four-edge-flavor.py")))
ctx.prec, ctx.cap = 192, 3
checks = base["checks"]
angular = base["angular"]
up, cp = base["up"], base["cp"]
umax, jmin, uerror = base["u_max"], base["j_min"], base["u_error"]
ref = angular["reference"]
C = ref["C"]
width = arb(".01")
samples = 8192
u0, u1, u2, u3 = (arb(v) for v in ref["U"][:4])


def up_row(x):
    return ((8*u3*x+4*u2)*x+2*u1-6*u3)*x+u0-2*u2


def entropy_bounds(a, b):
    """Use the same bounded exponent for the dual and for a candidate density."""
    def exponent(x):
        return -a*(up_row(x)-umax)+b*(ref["cp"](C*x)-jmin)

    real_bound = arb(-10000)
    absolute_bound = arb(0)
    for cell in range(256):
        real = width.cosh()*(arb(2*cell+1,1)/256-1)
        z = acb(real,arb(0,width.sinh()))
        f = exponent(z)
        real_bound = real_bound.max(f.real)
        absolute_bound = absolute_bound.max(abs(f))
    alias = 2*real_bound.exp()/((samples*width).exp()-1)
    assert alias < arb("1e-18")
    partition, energy_sum = arb(0), arb(0)
    totals = {key:arb(0) for key,*_ in checks}
    for i in range(samples//2+1):
        phi = 2*i*arb.pi()/samples
        f = exponent(phi.cos())
        w = f.exp()*(1 if i in (0,samples//2) else 2)
        partition += w
        energy_sum += w*f
        for key,g,*_ in checks:
            totals[key] += w*g(phi)
    z = partition/samples + arb(0,alias)
    assert z > 0
    dual = -z.log() - a*uerror
    primal = (energy_sum/samples + arb(0,alias*absolute_bound))/z - z.log()
    estimates = {}
    for key,_,error,_,_,_ in checks:
        # ch39-four-edge-flavor verifies these bounds for the three cosine rows.
        sup = arb(".00029") if key=="signed CP" else arb(1)
        estimates[key] = (totals[key]/samples + arb(0,alias*sup))/z + arb(0,error)
    return dual, primal, estimates


def verify_windows(estimates):
    for key,_,_,low,high,rms in checks:
        value = estimates[key].sqrt() if rms else estimates[key]
        assert arb(low)<value<arb(high), (key,value,low,high)


dual,_,_ = entropy_bounds(arb("1785899.55"),arb("1295622.10"))
_,primal,witness = entropy_bounds(arb("1785899.659"),arb("1295622.17554"))
verify_windows(witness)
assert arb("4.8663855687") < dual/arb(2).log()
assert primal/arb(2).log() < arb("4.8663856137")
print("relative entropy bounds in bits", (dual/arb(2).log()).lower().str(16),
      (primal/arb(2).log()).upper().str(16))


def gate_dual(t):
    return 1-arb("1772439.06")*(up(t)-umax-uerror)+arb("1285414.11")*(cp(t)-jmin)


# Integrate the positive part with a second derivative bound on every cell
# where the sign is determined, and an upper rectangle on all other cells.
cells = 32768
radius = arb.pi()/(2*cells)
pass_upper = arb(0)
for i in range(cells):
    m = (2*i+1)*radius
    val = gate_dual(m)
    interval = gate_dual(arb_series([m+arb(0,radius),1],prec=3))
    variation = radius*interval[1].abs_upper()
    if val+variation<0:
        continue
    if val-variation>0:
        pass_upper += val+radius**2*interval[2].abs_upper()/3
    else:
        pass_upper += arb(0).max(val+variation)
pass_upper /= cells

left = arb(".102434071722")
right = arb(".192473576975")
pass_lower = (right-left)/arb.pi()
witness = {key:base["arc_mean"](f,(left+right)/2,(right-left)/2,8192)+arb(0,error)
           for key,f,error,*_ in checks}
verify_windows(witness)
assert pass_lower > arb(".02866046466") and pass_upper < arb(".02866066686")
print("acceptance probability bounds", pass_lower.lower().str(16), pass_upper.upper().str(16))
