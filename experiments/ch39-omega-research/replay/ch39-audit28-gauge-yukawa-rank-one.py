"""冻结抽样第 28 行及其正面积邻域的独立事后证书。"""
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb

ROOT = Path(__file__).resolve().parent
audit = run_path(str(ROOT / "ch39-phase-density-audit512.py"))
six = run_path(str(ROOT / "ch39-adjacent-phase-density-lower-six-boxes.py"))
CODES = (382422, 382535)
INDEX = 28


def check_row():
    sample = (ROOT / "ch39-phase-density-audit512.u48be").read_bytes()
    digest = sha256(sample).hexdigest()
    assert digest == "0a5541869e91411e9302535cf682091fcd32e1cf289d40760a15fd38d07f1431"
    assert audit["parse_sample"](sample)[INDEX] == CODES
    rows = (ROOT / "ch39-phase-density-audit512-rows.jsonl").read_text().splitlines()
    row = json.loads(rows[INDEX])
    assert (row["index"], tuple(row["codes"]), row["sha256"]) == (INDEX, CODES, digest)
    assert (row["label"], row["reason"]) == ("?", "yukawa-lower-bound-insufficient")


def gauge_box(square, model, reference, phases, radius, refine):
    tables = square["tables_for"](model, reference, phases, radius)
    root = square["root_region"](tables)
    _, inside = square["decade"]["classify"](tables, root)
    assert inside > 0 and arb("-.45") < root[0] < arb("-.4")
    assert arb("1e15") < 1000 * root[1].exp() < arb("1e16")
    if refine:
        seeds = [x.mid().str(18, radius=False) for x in root]
        tight = square["decade"]["branches"]["root_box"](tables, *seeds, 117, refine=True)
        assert all(x.contains(y) for x, y in zip(root, tight))
        root = tight
    return *root, 1000*root[1].exp()


def verify():
    check_row()
    matter, model, reference, _, _, _, _ = audit["physics"]()
    square, src = matter["phase_cells"]["square"], matter["src"]
    cell = arb.pi()/2**24
    center = [(2*j+1)*cell for j in CODES]
    large = arb(".001")
    phases = {k: acb(0, x).exp() for k, x in zip(square["keys"], center)}
    assert 0 < cell < large < min(center)
    hgap, mass_floor = six["joint"]["matter_box"](center, large)
    assert hgap > arb(".08834") and mass_floor > 0
    zero = (0, 0, 0, 0)
    with patch.dict(src["ground"]["regge"]["native"], dict(zip(("a", "b"), center))):
        terms = src["noncommuting_terms"](arb(1))
        _, _, g = matter["residual_blocks"](matter["kernel_at"](zero, terms), src)
        eigen = src["at_fiber"](zero, terms)[0].eig(multiple=True)
        assert len(eigen) == 4 and all(z.imag.contains(0) and z.real > 0 for z in eigen)
        singular = sorted((z.real.sqrt() for z in eigen), key=lambda x: x.mid())
    motion = 16*large
    assert g > motion
    sign_loss = motion/(g-motion)
    gap = singular[1]-singular[0]-2*sign_loss
    assert gap > arb(".001")
    print("大盒零动量左奇异值第一、二档的间隔下界", gap.lower().str(14))
    for label, radius, fine in (("24 位原格", cell, True), ("半宽 0.001 方盒", large, False)):
        angles = [x+arb(0, radius.upper()) for x in center]
        strength = six["centered_strength"](angles)
        w, ell, scale = gauge_box(square, model, reference, phases, radius, fine)
        assert 0 < strength < arb(".49196")
        if fine:
            assert arb(".47939066") < strength < arb(".47939079")
            assert arb("-.40211251") < w < arb("-.40211181")
            assert arb("28.2758873") < ell < arb("28.2758972")
            assert arb("1.9057319e15") < scale < arb("1.9057508e15")
        else:
            assert arb(".47910068") < strength < arb(".47967879")
        print(label, "J、w、L、能标 GeV")
        for x in (strength, w, ell, scale):
            print(x.lower().str(16), x.upper().str(16))
    assert all(large < x < arb.pi()/2 for x in center)
    print("方盒与反号盒合计的归一相位面积", (2*(large/arb.pi())**2).str(14))


if __name__ == "__main__":
    verify()
