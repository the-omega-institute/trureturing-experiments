"""Replay the full-rank weighted Bell calibration in the fixed clock chart."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace


def replay(directory):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    helper = directory / "verify_bell_cut.py"
    assert sha256(helper.read_bytes()).hexdigest() == "51e061dd243c919e8e62ff3bdc26e5b97c95ad254dee7a60cd0a5775bc2c4a63"
    m = SimpleNamespace(**run_path(str(helper)))
    add, sc, mul, ten, tr = m.add, m.scale, m.multiply, m.tensor, m.pairing

    def tensor(*factors):
        result = factors[0]
        for factor in factors[1:]:
            result = ten(result, factor)
        return result

    def sub(a, b):
        return add(a, sc(-1, b))

    def trace(a):
        return tr(a, m.identity(len(a)))

    def commute_residual(a, b):
        return sub(mul(a, b), mul(b, a))

    bright = F(1, 2) * F(361, 650)
    w = bright / 2
    p = m.projector((1, 0, 0, 1))
    pbar = sub(m.identity(4), p)
    A = m.projector((1, 0))
    B = m.projector((3, 4))
    I2, I4, I16 = (m.identity(d) for d in (2, 4, 16))
    for projector in (A, B):
        assert mul(projector, projector) == projector
        assert mul(projector, sub(I2, projector)) == sc(0, I2)
    assert commute_residual(A, B) == ((0, F(12, 25)), (-F(12, 25), 0))
    N = sc(F(1, 85), add(sc(36, m.X), sc(77, m.Z)))
    assert mul(N, N) == I2
    ncminus = sc(F(1, 2), sub(I2, N))
    weighted = add(sc(F(7, 5), A), sc(F(3, 5), B))
    assert weighted == add(I2, sc(F(17, 25), N))
    assert mul(weighted, ncminus) == sc(F(8, 25), ncminus)

    # Each C instrument has a rejected sign and the two settings have priors 7/10 and 3/10.
    IA, IB = tensor(m.identity(8), A), tensor(m.identity(8), B)
    success = sc(bright, add(sc(F(7, 10), mul(IA, IA)), sc(F(3, 10), mul(IB, IB))))
    assert success == sc(w, tensor(m.identity(8), weighted))
    assert F(42, 25) * w < 1
    assert tr(success, tensor(sc(F(1, 8), m.identity(8)), m.projector((1, 0)))) == F(202, 125) * w
    assert tr(success, tensor(sc(F(1, 8), m.identity(8)), m.projector((0, 1)))) == F(48, 125) * w

    tau = m.matrix(4, lambda i, j: (F(3, 8), F(1, 4), F(1, 4), F(1, 8))[i] if i == j else 0)
    assert trace(tau) == 1
    assert tau == add(sc(F(1, 4), I4), sc(F(1, 16), add(ten(m.Z, I2), ten(I2, m.Z))))
    eps = F(1, 20)
    target = tensor(p, I2, I2)
    negative = sub(I16, target)
    H = [add(sc(1 - eps, p), sc(eps, tau)), add(sc((1 - eps) / 3, pbar), sc(eps, tau))]
    Fplus = (1, 0, 0, 1)
    Fminus = (1, 0, 0, -1)
    psi = (0, 1, 1, 0)
    def apply(a, v):
        return tuple(sum(x*y for x, y in zip(row, v)) for row in a)
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))

    assert tuple(dot(Fplus, apply(a, Fminus)) / 2 for a in H) == (F(1, 160),) * 2
    assert tuple(dot(psi, apply(a, psi)) / 2 for a in H) == (F(1, 80), F(79, 240))
    floors_sr = []
    for hs, desired, complement, t, sign in zip(H, (Fplus, Fminus), (Fminus, Fplus), (F(77, 80), F(79, 240)), (1, -1)):
        b = dot(desired, apply(hs, complement)) / 2
        c = dot(complement, apply(hs, complement)) / 2
        assert dot(desired, apply(hs, desired)) / 2 == t and b == F(1, 160) and c > 0
        lam = t - b*b / c
        floors_sr.append(lam)
        sector = p if sign == 1 else pbar
        minimizing_vector = tuple(x - (b/c)*y for x, y in zip(desired, complement))
        residual = sub(hs, sc(lam, sector))
        assert apply(residual, minimizing_vector) == (0,) * 4
        assert dot(minimizing_vector, apply(sector, minimizing_vector)) == 2
        assert dot(psi, apply(residual, psi)) / 2 >= 0
        assert commute_residual(hs, sector) != sc(0, I4)
    assert floors_sr == [F(307, 320), F(313, 960)]

    selected = [sc(w / 4, tensor(hs, I2, weighted)) for hs in H]
    for hs, selected_state in zip(H, selected):
        pre_selection = tensor(hs, sc(F(1, 2), I2), sc(F(1, 2), I2))
        branch_a = sc(bright*F(7, 10), m.branch(IA, pre_selection))
        branch_b = sc(bright*F(3, 10), m.branch(IB, pre_selection))
        assert add(branch_a, branch_b) == selected_state
        assert commute_residual(branch_a, branch_b) != sc(0, I16)
    assert [trace(x) for x in selected] == [w, w]
    assert [m.rank(tuple((row,) for row in x)) for x in selected] == [16, 16]
    assert all(commute_residual(x, target) != sc(0, I16) for x in selected)
    floors = [F(2, 25) * w * lam for lam in floors_sr]
    assert floors == [307*w/4000, 313*w/12000]
    def psd(a):
        rows = [list(row) for row in a]
        for j in range(len(rows)):
            pivot = rows[j][j]
            if pivot < 0 or (pivot == 0 and any(rows[j][j+1:])):
                return False
            if pivot:
                for k in range(j+1, len(rows)):
                    for l in range(j+1, len(rows)):
                        rows[k][l] -= rows[k][j]*rows[j][l]/pivot
        return True

    for a, lam, sector in zip(selected, floors, (target, negative)):
        assert psd(sub(a, sc(w/2000, I16)))
        assert psd(sub(a, sc(lam, sector)))
        assert not psd(sub(a, sc(lam+w/10**8, sector)))
        eta = w/4000
        witness = sub(a, sc(eta, I16))
        assert psd(witness) and psd(sub(witness, sc(lam/2, sector)))
    wrong = [tr(negative, selected[0]), tr(target, selected[1])]
    ratios = [err/lam for err,lam in zip(wrong,floors)]
    assert wrong == [3*w/80, w/80]
    assert ratios == [F(150, 307), F(150, 313)]
    assert all(tr(tensor(m.Z, I2, I2, N), x) == 17*w/2000 for x in selected)

    # Pauli products with an even number of Y's are rational real matrices.
    # With odd Y count the unsigned real skew matrix has zero pairing.
    words = list(product("IXYZ", repeat=4))
    paulis = dict(I=I2, X=m.X, Y=m.J, Z=m.Z)
    moments = []
    for x in selected:
        measured = {}
        reconstructed = sc(0, I16)
        for word in words:
            unsigned = tensor(*(paulis[letter] for letter in word))
            r = word.count("Y")
            if r % 2:
                assert tr(unsigned, x) == 0
                continue
            observable = sc((-1) ** (r // 2), unsigned)
            value = tr(observable, x)
            if value:
                measured["".join(word)] = str(value)
                reconstructed = add(reconstructed, sc(value / 16, observable))
        assert reconstructed == x
        moments.append(measured)
    assert [[len(s), s["IIII"], s["ZIII"]] for s in moments] == [[18, str(w), str(w/80)]] * 2

    timing_bytes = (directory / "completed-selection-timing.replay.json").read_bytes()
    assert sha256(timing_bytes).hexdigest() == "40150709142d1c1d4c3984be0fec254169d627ed92e9d2f3d9a7e2e37797c4d3"
    slots_bytes = (directory / "exclusive-reference-slots.replay.json").read_bytes()
    assert sha256(slots_bytes).hexdigest() == "f9ee7c97910551576ea97631c353ef5352e76adf9935856f04cee91dedaa8dd3"
    slots = json.loads(slots_bytes)["placements_site_start_finish"]
    timing = json.loads(timing_bytes)["accepted_order_site_start_finish"]

    def margin(before, after):
        return after[1] - before[2] - abs(after[0] - before[0])

    pair, ab, matcher = (timing[key] for key in ("pair", "AB", "matcher"))
    assert margin((28, 49, 49), pair) == 1
    assert margin((16, -60, -59), (32, 5, 6)) == 48
    assert margin((16, 28, 29), pair) == 9
    assert margin(slots["T_release"], pair) == margin(slots["switch"], pair) == 1
    assert margin(pair, matcher) == margin(ab, matcher) == 1
    assert margin(ab, pair) == -1

    return dict(w=str(w), sharp_floors=list(map(str, floors)), wrong=list(map(str, wrong)),
               cap=str(max(ratios)), uniform_lower_bound=str(w/2000),
               selection_min=str(8*w/25), selection_max=str(42*w/25),
               low_control_weight=str(4*w/25), moments=moments)


if __name__ == "__main__":
    print(json.dumps(replay(Path(__file__).resolve().parent), sort_keys=True))
