# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.8.0"]
# ///
"""Certify optimal additive and fractional calibration of the first 384 zero clocks."""
from collections import defaultdict
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

experiment = run_path(str(Path(__file__).with_name("zero-clock-height-tolerance.py")))
gate = experiment["model"]
rate_class = (-1, 1, 1, -1, 1, -1)


def isolated_event(heights, logs, index, parameter, scale, side, transition):
    """All bits except the one at this node stay constant across this parameter."""
    coordinate, harmonic, cut_index = transition[3]
    bit = 6*(coordinate // 3) + 3*harmonic + coordinate % 3
    assert (cut_index % 2 == 0) == side  # Nominal side (left if True) has positive bit.
    address = gate["signed_address"](heights[index-1], logs)
    assert not address & (1 << bit)
    at_event = 0
    for node, height in enumerate(heights, 1):
        shifted = height + parameter * scale(height)
        for j, frequency in enumerate(logs):
            for k in (0, 1):
                cosine = ((k+1)*frequency*shifted).cos()
                if (node, j, k) == (index, coordinate, harmonic):
                    assert cosine.contains(0)
                    continue
                assert cosine > 0 or cosine < 0
                if node == index and cosine < 0:
                    at_event |= 1 << (6*(j//3) + 3*k + j%3)
    # Intervening sign cuts can leave the rotor class unchanged.
    nominal_class = gate["rotor_class"](address)
    assert gate["rotor_class"](at_event) == nominal_class
    assert gate["rotor_class"](at_event ^ (1 << bit)) is None


def verify_rate_witness():
    ray = (1, 2, 2, -3)
    conjugate = (1, -2, -2, 3)
    dot = gate["model"]["dot"]
    multiply = gate["model"]["multiply"]
    hits = set()
    for left in gate["vertices"]:
        rotated = multiply(multiply(conjugate, (0, *left)), ray)[1:]
        for right in gate["vertices"]:
            if dot(rotated, right) == -dot(ray, ray):
                hits.add(gate["simultaneous_sign_class"](left, right))
    assert hits == {rate_class}


def verify_joint_region(heights, groups, neighbors, offset_limit, rate_limit):
    height_96, height_328, height_359 = (heights[i-1] for i in (96, 328, 359))
    distance_328 = height_328 - neighbors[328][0][0]
    distance_359 = neighbors[359][1][0] - height_359
    assert distance_359 < distance_328 and height_359 > height_328
    corner_rate = (distance_328-offset_limit)/(height_328-height_96)
    corner_offset = offset_limit - height_96*corner_rate
    assert arb("0.00410599067150464") < corner_offset < arb("0.00410599067150467")
    assert arb("0.0000235309630345940") < corner_rate < arb("0.0000235309630345942")
    vertices = ((offset_limit, 0), (corner_offset, corner_rate), (0, rate_limit))
    safe = {}
    for label, rows in groups.items():
        representatives = []
        for index, _ in rows:
            height = heights[index-1]
            left, right = neighbors[index]
            margin = min(height-left[0], right[0]-height)
            if all(offset + height*rate < margin for offset, rate in vertices):
                representatives.append(index)
        safe[label] = representatives
    special = {experiment["target_class"], rate_class}
    assert all(rows for label, rows in safe.items() if label not in special)
    assert len(safe[None]) == 273
    assert height_96 - neighbors[96][0][0] > offset_limit
    assert neighbors[328][1][0] - height_328 > distance_328
    chosen = [96, 328]
    chosen.extend(rows[0] for label, rows in safe.items() if label is not None and label not in special)
    assert len(chosen) == 32
    print("Joint offset-rate corner", corner_offset, corner_rate)
    print("Inactive indices strictly safe on the entire polygon", len(safe[None]))
    print("Active indices for one rule on the entire polygon", sorted(chosen))


def main():
    verify_rate_witness()
    ctx.prec = 140
    heights = [zero.imag for zero in acb.zeta_zeros(1,384)]
    logs = [arb(p).log() for p in experiment["primes"]]
    transitions = experiment["class_boundaries"](logs)
    additive = 749*arb.pi()/(4*logs[5]) - heights[95]
    fractional = 1 - 407*arb.pi()/(2*logs[1]*heights[327])
    assert arb("0.0000305865774826607") < fractional < arb("0.0000305865774826609")
    assert arb("0.009502520866446397") < additive < arb("0.009502520866446399")
    neighbors = {}
    cursor = 0
    groups = defaultdict(list)
    for index, height in enumerate(heights, 1):
        while transitions[cursor][0] < height:
            cursor += 1
        left, right = transitions[cursor-1:cursor+1]
        assert left[0] < height < right[0] and left[2] == right[1]
        address = gate["signed_address"](height, logs)
        label = gate["rotor_class"](address)
        assert label == right[1]
        margin = min(height-left[0], right[0]-height)/height
        groups[label].append((index, margin))
        neighbors[index] = (left, right)
    assert len(groups) == 33
    assert [i for i,_ in groups[experiment["target_class"]]] == [96]
    assert [i for i,_ in groups[rate_class]] == [328,359]
    safe = {label:[i for i,r in items if r > fractional] for label,items in groups.items()}
    assert not safe[rate_class] and len(safe[None]) == 276
    assert all(safe[label] for label in groups if label != rate_class)
    left_328, right_328 = neighbors[328]
    left_359, right_359 = neighbors[359]
    right_96 = neighbors[96][1]
    assert left_328[3] == (1,0,203) and left_328[1] is None
    assert fractional < right_328[0]/heights[327] - 1
    assert right_96[3] == (5,1,374) and right_96[2] is None
    assert (right_359[0] / heights[358] - 1) < fractional
    assert left_359[0] < heights[358] < right_359[0]
    unit = lambda height: arb(1)
    linear = lambda height: height
    isolated_event(heights, logs, 96, additive, unit, True, right_96)
    isolated_event(heights, logs, 328, -fractional, linear, False, left_328)
    parameter_359 = right_359[0]/heights[358] - 1
    isolated_event(heights, logs, 359, parameter_359, linear, True, right_359)
    verify_joint_region(heights, groups, neighbors, additive, fractional)
    print("Maximum common additive offset", additive)
    print("Maximum common fractional rate error", fractional)
    print("Earlier exit of index 359", parameter_359, right_359[3])
    print("Strictly safe inactive nodes", len(safe[None]))
    print("Rate-optimal active representatives", sorted([328]+[ids[0] for k,ids in safe.items() if k not in (None,rate_class)]))


if __name__ == "__main__":
    main()
