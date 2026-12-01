"""Bound the four CKM preparation windows against the full xi residue prior."""
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_series, ctx

here = Path(__file__).parent
native = run_path(str(here/"ch39-native-three-face-flavor.py"))
angular, ref = native["angular"],native["angular"]["reference"]
shell = run_path(str(here/"ch39-arc-relative-determinant.py"))
ctx.prec,ctx.cap = 144,3
frequency = shell["b"]-shell["a"]
mass,moments = run_path(str(here/"ch39-xi-flavor-moments.py"))["residue_moments"](frequency,128)
stored = json.loads((here/"ch39-xi-four-window-majorants.json").read_text())
polynomials = [[arb(v)/10**12 for v in stored[name]] for name in ("pass","entropy")]
u_error,u_max,j_min = angular["up_error"],angular["up_ceiling"],angular["cp_floor"]
a_pass,b_pass = arb("2027970.792"),arb("1444924.156")
a_ent,b_ent = arb("3299350.058"),arb("2397590.712")


def dual_functions(angle):
    u,j = angular["up"](angle),angular["cp"](angle)
    score = 1-a_pass*(u-u_error-u_max)+b_pass*(j-j_min)
    exponent = -a_ent*(u-u_max)+b_ent*(j-j_min)
    return score,exponent.exp()


def certify_majorant(i,coeffs):
    nodes = 8192
    fourier = [acb(0)]*nodes
    fourier[0] = acb(coeffs[0])
    for k,c in enumerate(coeffs[1:],1):
        fourier[k] = fourier[-k] = acb(c/2)
    samples = acb.dft(fourier)
    excess = arb(0)
    for k in range(nodes//2+1):
        angle = 2*k*arb.pi()/nodes
        excess = excess.max(dual_functions(angle)[i]-samples[k].real)
        if i==0:
            excess = excess.max(-samples[k].real)
    radius = arb.pi()/nodes
    curvature = arb(0)
    for k in range(nodes//2):
        mid = (2*k+1)*radius
        cell = arb_series([mid+arb(0,radius),1],prec=3)
        curvature = curvature.max(dual_functions(cell)[i][2].abs_upper())
    second = sum(k**2*abs(c) for k,c in enumerate(coeffs))
    # Error of the linear interpolant at the point of maximum deviation.
    coeffs[0] += (excess+radius**2*(second/2+curvature)).upper()


for i,coeffs in enumerate(polynomials):
    certify_majorant(i,coeffs)
integrals = [sum(c*m for c,m in zip(row,moments)) for row in polynomials]
pass_mass,partition,energy = arb(0),arb(0),arb(0)
checks = native["checks"]
primal = [[arb(0) for _ in checks] for _ in range(2)]
for first in range(1,8193,128):
    zeros = acb.zeta_zeros(first,128)
    assert len(zeros)==128
    for n,zero in enumerate(zeros,first):
        h = zero.imag
        measure = 1/(mass*h**2)
        angle = frequency*h
        obs = [f(angle) for _,f,*_ in checks]
        u,j = obs[0],obs[2]
        assert checks[0][0]=="up" and checks[2][0]=="signed CP"
        score = 1-a_pass*(u-u_error-u_max)+b_pass*(j-j_min)
        exponent = -a_ent*(u-u_max)+b_ent*(j-j_min)
        harmonics = [(k*angle).cos() for k in range(len(moments))]
        # Integrate the original function on this prefix and leave its
        # majorant only on the complementary infinite positive measure.
        for i,value in enumerate((arb(0).max(score),exponent.exp())):
            poly = sum(c*t for c,t in zip(polynomials[i],harmonics))
            integrals[i] += measure*(value-poly)

        feasible = -arb("3345138.347")*(u-u_max)+arb("2431156.380")*(j-j_min)
        weight = feasible.exp()
        energy += measure*weight*feasible
        partition += measure*weight
        if n==34:
            accept = arb(".032113919")
        elif n==37:
            accept = arb(".156453006")
        else:
            assert not score.contains(0)
            accept = arb(int(score>0))
        pass_mass += measure*accept
        for k,val in enumerate(obs):
            primal[0][k] += measure*accept*val
            primal[1][k] += measure*weight*val

for totals,normalization in zip(primal,(pass_mass,partition),strict=True):
    for total,(name,_,error,lo,hi,rms) in zip(totals,checks,strict=True):
        value = total/normalization+arb(0,error)
        if rms:
            value = value.sqrt()
        assert arb(lo)<value<arb(hi)
        print("strict feasibility",name,value.str(15))
lower = (-integrals[1].log()-a_ent*u_error)/arb(2).log()
upper = (energy/partition-partition.log())/arb(2).log()
assert arb("7.2943")<lower and upper<arb("7.3658")
assert arb(".00319738")<pass_mass and integrals[0]<arb(".00343262")
print("pass bounds",pass_mass.str(15),integrals[0].str(15))
print("KL bounds in bits",lower.str(15),upper.str(15))
