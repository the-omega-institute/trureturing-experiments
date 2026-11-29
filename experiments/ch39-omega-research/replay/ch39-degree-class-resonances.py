"""内外站可独立响应时五个实际零点窗的最大同时命中数。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb


def window_rows(modes, center, reference, eps, mass):
    pi = arb.pi()
    low, high = center - eps, center + eps
    domain = low.union(high)
    distance = abs(center - reference) + eps
    drift = distance / (reference - distance - mass)
    error = (-drift).union(drift)

    def folded(offset):
        shifted = domain + offset
        turns = shifted.floor().unique_fmpz()
        assert turns is not None
        band = (shifted - turns) * pi + error
        assert 0 < band < pi
        return band

    rows = []
    for k in range(8):
        t = (low + eps*k/4).union(low + eps*(k+1)/4)
        beta2 = 2 * pi * (t + arb(".5"))
        _, singular = modes(t)
        rows.append((beta2.cos(), beta2.sin(), [s**2 for s in singular]))
    return folded(arb(".5")), folded(arb(0)), rows, 6 * drift


def exclude_angle_boxes(all_possible):
    visits = 0
    deepest = 0
    pi = arb.pi()
    half = arb(1)/2

    def visit(s0, t0, v0, step, depth):
        nonlocal visits, deepest
        visits += 1
        deepest = max(depth, deepest)
        s, t, v = (x.union(x + step) for x in (s0, t0, v0))
        z = t + v - s
        if z < 0 or z > 1 or abs(t - s) > half or abs(v - s) > half:
            return
        s, t, v = pi*s, pi*t, pi*v
        if not all_possible(s, t, v):
            return
        if depth >= 16:
            raise AssertionError(f"未排除的角度盒 {s}, {t}, {v}")
        substep = step/2
        for ds, dt, dv in product((arb(0), substep), repeat=3):
            visit(s0 + ds, t0 + dt, v0 + dv, substep, depth + 1)

    visit(arb(0), arb(0), arb(0), arb(1), 0)
    print("五窗排除闭格数、最深层", visits, deepest)


def exclude_five(windows):
    def all_possible(s, t, v):
        total = t + v
        co, si = total.cos(), total.sin()
        diff, mix = (t - v).cos(), (total - 2*s).cos()
        for dark, excess, rows, margin in windows:
            if s.overlaps(dark) or t.overlaps(excess):
                continue
            def may_vanish(c, b, q):
                residual = c*co + b*si + diff - q*(diff + mix)
                return not (abs(residual) > margin)
            if not any(may_vanish(c, b, q) for c, b, squares in rows for q in squares):
                return False
        return True

    exclude_angle_boxes(all_possible)


def responses(t, mass):
    return [arb(w) / (2*(t - mass)) for w in (138**2, 93**2, 2*138**2, 93**2)]


def witness_residual(modes, t, mass, k):
    ao, do, ai, di = [x.atan() for x in responses(t, mass)]
    beta = arb.pi() * (t + arb(".5"))
    s, u, v = do + di, ao + di, do + ai
    if k is None:
        return (beta - s).sin()
    _, singular = modes(t)
    q = singular[k]**2
    return (2*beta-u-v).cos() + (1-q)*(u-v).cos() - q*(u+v-2*s).cos()


def check_matrix(wave, modes, t, mass):
    short, singular = modes(t)
    bonds, original = wave["propagation_matrix"](short, t)
    ao, do, ai, di = [(1-acb(0,x))/(1+acb(0,x)) for x in responses(t, mass)]
    port_scatter = acb_mat(36, 36)
    for i, (station, _) in enumerate(bonds):
        a, d, degree = (ao, do, 3) if station < 6 else (ai, di, 6)
        for j, (other, _) in enumerate(bonds):
            if other == station:
                port_scatter[i,j] = (a-d)/degree + (d if i == j else 0)
    actual = (port_scatter * original).charpoly()
    phase2 = acb(0, 2*arb.pi()*(t+arb(".5"))).exp()
    # 已有 Kirchhoff 散射本身在差分上带负号。
    bo, bi = -do, -di
    for z in (acb(2,1), acb(1,-1)):
        w = z*z
        expected = (w-phase2*bo*bi)**9 * (w-phase2*ao*bi)**3
        for sigma in singular:
            trace = phase2 * (ao*bi + bo*ai + sigma**2*(ao-bo)*(ai-bi))
            determinant = phase2**2 * ao*bo*ai*bi
            expected *= w*w - trace*w + determinant
        assert actual(z).overlaps(expected)


def verify():
    root = Path(__file__).resolve().parent
    shell = run_path(str(root/"ch39-three-spoke-visible-spectrum.py"))
    mass = run_path(str(root/"ch39-finite-pole-clock-scattering.py"))["mass_bound"](shell)
    wave = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))
    modes = wave["circle_modes"]()
    eps = arb(".005")
    centers = {n: acb.zeta_zero(n).imag for n in range(11429,11434)}
    exclude_five([window_rows(modes, h, centers[11431], eps, mass) for h in centers.values()])
    check_matrix(wave, modes, centers[11431], mass)
    for n, k in ((11430,1), (11431,None), (11432,0), (11433,1)):
        h = centers[n]
        lo, hi = (witness_residual(modes, t, mass, k) for t in (h-eps, h+eps))
        assert lo*hi < 0
        print(n, "傅里叶标号" if k is not None else "纯差分", k, lo.str(10), hi.str(10))


if __name__ == "__main__":
    verify()
