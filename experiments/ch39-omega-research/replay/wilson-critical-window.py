"""Recheck the reflected Wilson window and Laplace determinants.

Run with python-flint and the trureturing-experiments replay directory at
ba0ac9539cdb641744054bf3a0398494f4cba1c8 as the sole argument.
"""

from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, ctx


if len(sys.argv) != 2:
    raise SystemExit("Usage: wilson-critical-window.py <pinned replay directory>")

root = Path(sys.argv[1]).resolve(strict=True)


def read(suffix):
    return run_path(str(root / f"ch39-{suffix}.py"))


physical = read("first-three-mode-observables")
shell = read("three-ray-chiral-boundary")
winding = read("mincut-global-winding")
fixed = read("height-independent-flavor-vacuum")
angles = read("mincut-reference-ckm-action")
flavor = read("chiral-neutral-flavor-phase")
inertia = read("neutral-mean-phase-inertia")
spectral = read("twentyseven-coefficient-window")
ctx.prec, ctx.cap = 384, 3
x = arb("-.01046")
y = x - angles["reference_angles"](flavor)[0]
model, initial = physical["model_inputs"]()
chiral = physical["joint"]["chiral"]
supply = chiral["source"]["spectral_supplier"](model)
radius_s, radius_t = arb("9e-6"), arb("2e-7")
cap = arb(23) / 25 * arb(2) ** -20 / 14**2
delta = arb(0).union(cap)
shell_cap = ((2 * 36 + 15) * 4 + arb(36) / 3) * cap
center = {
    724: acb(0, -x).exp(),
    804: acb(0, -y).exp(),
}
levels = supply(arb("1e13"), clocks=center)
neutral = chiral["ordered"]([value for value, q in levels if q == 0])
bands = {
    q: spectral["bands"](
        shell, inertia, q, -x + arb(0, radius_s + radius_t),
        -y + arb(0, radius_s), delta,
    )
    for q in model["charges"]
}
bands[0] = [value + arb(0, shell_cap) for value in neutral]
third = max(bands[q][2].upper() for q in model["charges"])
fourth = min(bands[q][3].lower() for q in model["charges"])
assert third < arb("7.828") and fourth > arb("10.572")
_, alpha, curve = physical["layer_observables"](model, initial, bands)
assert arb(".11837") < alpha < arb(".11839")
assert arb(".99998") < curve < arb("1.00002")
print("reflected box upper third lower fourth", third.str(18), fourth.str(18))
print("reflected box strong coupling curvature", alpha.str(18), curve.str(18))

tri = winding["terms"](shell)
weights = fixed["minimum_order_weights"](winding, tri, x, y)
height = acb.zeta_zero(1).imag
offset = shell["soft"]["point"]["study"]["offset"]
deltastar = arb(23) / 25 * arb(2) ** -20 / (height**2 + offset)


def det_at(softening, xx, yy):
    modes = [(q, [weight * coeff for coeff in winding["coeff"](tri, q, softening)])
             for q, weight in weights.items()]
    _, _, aa, ab, bb = winding["derivatives"](modes, xx, yy)
    determinant = aa * bb - ab**2
    assert aa > 0 and determinant > 0
    return determinant

unit = det_at(arb(0), x, y)
reflected_unit = det_at(arb(0), -x, -y)
first = det_at(deltastar, x, y)
for determinant in (unit, reflected_unit):
    assert arb("4575468.3430") < determinant < arb("4575468.3431")
assert arb("4575468.4117") < first < arb("4575468.4118")
ratio = (unit / first).sqrt() / 2
assert arb("0.49999999624") < ratio < arb("0.49999999625")

print("positive and reflected unit det Hessian", unit.str(24), reflected_unit.str(24))
print("first height det Hessian", first.str(24))
print("first to total unit Laplace prefactor ratio", ratio.str(24))
