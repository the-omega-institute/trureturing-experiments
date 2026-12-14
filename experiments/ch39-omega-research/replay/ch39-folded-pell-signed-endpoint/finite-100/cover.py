"""R529 backward interval unions with physically tagged exact DFA counts."""

SCALE = 10**35
SEED = 3*SCALE//4


def merge(boxes):
    merged = []
    for lo, hi in sorted(boxes):
        assert 0 < lo <= hi
        if merged and lo <= merged[-1][1]:
            merged[-1] = merged[-1][0], max(hi, merged[-1][1])
        else:
            merged.append((lo, hi))
    return merged


def advance(layer, tags, contexts):
    next_layer = []
    for moves in contexts:
        next_row = []
        for tag in range(16):
            count, boxes = 0, []
            for row, (context, gain_lo, gain_hi) in enumerate(moves):
                child_count, child_boxes = layer[context][tags[row][tag]]
                count += child_count
                boxes.extend((lo*SCALE//gain_hi, -(-hi*SCALE//gain_lo))
                             for lo, hi in child_boxes)
            next_row.append((count, merge(boxes)))
        next_layer.append(next_row)
    return next_layer


def scan(first, last, tags, contexts, suffixes, residual, excluded_count=0):
    cells = []
    for tag in range(16):
        boxes = [cut for cut, allowed in suffixes if allowed[tag]]
        cells.append((len(boxes), merge(boxes)))
    layer = [cells]*len(contexts)
    by_depth = {}
    for depth in range(74, last+1):
        if depth >= first:
            roots = {}
            for start, physical_tag in ((0, 10), (2, 4)):
                count, boxes = layer[0][start]
                assert (count > 0) == bool(boxes)
                separation = min((max(lo-SEED, SEED-hi) for lo, hi in boxes), default=None)
                roots[physical_tag] = {
                    "tagged_words": count,
                    "root_ratio_intervals_e35": boxes,
                    "seed_separation_lower_e35": separation,
                }
            count = sum(r["tagged_words"] for r in roots.values())
            assert count == len(suffixes)*3**(depth-74)
            signed_count = excluded_count*3**(depth-74)
            assert count + signed_count == 58*3**(depth-74)
            prior = residual["finite_ratio_scan"].get(str(depth))
            if prior and not excluded_count:
                assert [r["tagged_words"] for r in roots.values()] == [
                    prior["counts_by_terminal_tag"][str(tag)] for tag in roots]
            passes = all(r["seed_separation_lower_e35"] is None or
                         r["seed_separation_lower_e35"] > 0 for r in roots.values())
            by_depth[depth] = {"outcome": "excluded" if passes else "overlap",
                               "signed_excluded_words": signed_count, "tags": roots}
        if depth < last:
            layer = advance(layer, tags, contexts)

    return by_depth
