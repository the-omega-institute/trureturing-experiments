"""804dea20 冻结决定后的补证，只分类公开表中唯一的匿名弃权三元组。"""
import csv
from fractions import Fraction
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb

ROOT = Path(__file__).resolve().parent
frozen = run_path(str(ROOT/"ch39-three-readout-holdout16-decode.py"))
residual_blocks = run_path(str(ROOT/"ch39-yukawa-source-holdout16-reveal.py"))["residual_blocks"]


def inputs():
    with (ROOT/"ch39-three-readout-holdout16-decisions.tsv").open() as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        assert tuple(rows.fieldnames) == (*frozen["COLUMNS"], "decision")
        selected = [tuple(int(row[key]) for key in frozen["COLUMNS"])
                    for row in rows if row["decision"] == "abstain"]
    assert len(selected) == 1
    return selected[0]


def compatible_witness(decoder, codes, box):
    # 由三元组的前两项在覆盖盒中作牛顿近似，然后独立认证一个舍入单元内部点。
    point = [arb("0.320187185486900693"),arb("5.97699458094654002")]
    assert all(b.contains(x) for b,x in zip(box,point))
    shell = decoder.density["shell"]
    phase = {d:acb(0,x).exp() for d,x in zip((724,804),point)}
    full = shell["matrix"](0,phase)
    inv = full.inv()
    values = (full.det().real.log()-shell["logdet"](0,{}),1/inv[0,0].real,1/inv[1,1].real)
    residual = max(abs(2**26*v-k).upper() for v,k in zip(values,codes))
    assert residual < arb(".375")
    print("内部相位见证的最大偏差，量化单位",residual.str(12))


def kernel(terms, indices, source):
    out = terms[0]
    for row, j in zip(terms[1],indices):
        hop = row[j]
        out = out+hop+source["adj"](hop)
    return out


def classify(decoder, codes):
    boxes = decoder.faces(codes)
    assert boxes is not None and len(boxes) == 1
    box = decoder.contract(boxes[0],codes)
    assert box is not None
    compatible_witness(decoder,codes,box)
    center = [v.mid() for v in box]
    radius = max(abs(v-c).upper() for v,c in zip(box,center))
    assert arb(".0001423") < radius < arb(".0001424")
    print("覆盖盒，两个坐标的下端和上端", [(v.lower().str(13),v.upper().str(13)) for v in box])

    unit = Fraction(1)
    label,h,hgap,margin,_ = decoder.density["grid"]["certify"](unit,unit,*box,decoder.trig,decoder.modes)
    assert h == (1,12,12,1) and label != "zero" and hgap > arb(".0358") and margin > arb(".9115")
    fiber = decoder.density["fiber"]
    geom = fiber["geom"]
    source = geom["scan"]["source"]
    t = arb(1)
    motion = 16*radius
    with patch.dict(source["ground"]["regge"]["native"],dict(zip(("a","b"),center))):
        f, midpoint = geom["approximate_lowest"](t,decoder.modes)
        terms = source["noncommuting_terms"](t)
        assert f == (0,0,0,0)
        _, center_hi = source["bracket"](source["at_fiber"](f,terms))
        threshold = center_hi+arb("1.85")*(midpoint-center_hi)
        _, _, ref_gap = residual_blocks(kernel(terms,(0,0,0,0,0),source),source)
        ref_motion = motion/(ref_gap-motion)
        ref_upper = (center_hi+ref_motion).upper()
        assert ref_gap > arb("3.2905") and ref_upper < arb(".09839")
        least_gap, least_higgs = arb(20), arb(4)
        weakest_indices = None
        floor = arb(".105")
        count = 0
        for k, indices in decoder.modes:
            blocks, error, gap = residual_blocks(kernel(terms,indices,source),source)
            if gap < least_gap:
                least_gap, weakest_indices = gap, indices
            else:
                least_gap = least_gap.min(gap)
            assert gap > motion
            if k == f:
                continue
            local_motion = motion/(gap-motion)
            # 逐纤维对中心厄米块检验正定。平方根抵消 residual_blocks 的算子误差。
            safe = ((floor+local_motion)**2+error).sqrt()
            assert all(source["positive"](block,safe) for block in blocks)
            if k == h:
                for momentum in (k,tuple(-v%13 for v in k)):
                    local_indices = (*momentum,-sum(momentum)%13)
                    _, _, local_gap = residual_blocks(kernel(terms,local_indices,source),source)
                    lower, _ = source["bracket"](source["at_fiber"](momentum,terms))
                    least_higgs = least_higgs.min(lower-motion/(local_gap-motion))
            count += 1
        assert count == 14280 and least_higgs > arb(".10636")
        assert least_gap > arb(".06024") and floor-ref_upper > arb(".00661")
        global_motion = motion/(least_gap-motion)
        frozen_margin = threshold-center_hi-2*global_motion
        assert frozen_margin < -arb(".0697")
        print("冻结判据的中心间隔、全格核隙、单端移动、双端剩余",
              (threshold-center_hi).str(12),least_gap.str(12),global_motion.str(12),frozen_margin.str(12))
        print("全盒零动量上界、其余代表统一下界、两希格斯动量下界、希格斯竞争间隔、J",
              ref_upper.str(12),floor.str(12),least_higgs.str(12),hgap.str(12),0)
    # 冻结程序的第一次二分先取两个低半区。用一条中心纤维单独限制该子盒的全格隙。
    child = [v.lower().union(v.mid()) for v in box]
    cc = [v.mid() for v in child]
    child_motion = 16*max(abs(v-c).upper() for v,c in zip(child,cc))
    with patch.dict(source["ground"]["regge"]["native"],dict(zip(("a","b"),cc))):
        child_f, mid = geom["approximate_lowest"](t,decoder.modes)
        child_terms = source["noncommuting_terms"](t)
        _, hi = source["bracket"](source["at_fiber"](child_f,child_terms))
        _, _, one_gap = residual_blocks(kernel(child_terms,weakest_indices,source),source)
        # 原判据取全格各个 residual_blocks 下界中的最小值，必不超过这里的 one_gap。
        remaining = arb("1.85")*(mid-hi)-2*child_motion/(one_gap-child_motion)
        assert one_gap > child_motion and remaining < -arb(".0297")
        print("冻结程序首个子盒的双端剩余上界",remaining.upper().str(12))


def verify():
    original = acb.zeta_zero
    def old_reference(n):
        assert n in (35,36)
        return original(n)
    codes = inputs()
    with patch.object(acb,"zeta_zero",old_reference), patch.object(acb,"zeta_zeros",side_effect=AssertionError), \
         patch.object(arb,"zeta_nzeros",side_effect=AssertionError):
        decoder = frozen["Decoder"]()
        print("匿名弃权三元组",codes,flush=True)
        classify(decoder,codes)


if __name__ == "__main__":
    verify()
