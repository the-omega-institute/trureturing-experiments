"""Verify signed physical cuts, exact accepting tags and rooted native lifts."""
from fractions import Fraction as F
from math import isqrt

from audit import Q as GRID, RETENTION

CAP = F(137, 10000)
CLOSED_BAND = tuple(F(endpoint, GRID) for endpoint in RETENTION)


def physical_trace(crossings, word, box):
    c, ratio, w, trace, magnitude = [
        tuple(F(number, GRID) for number in box[i:i+2]) for i in range(0, 10, 2)
    ]
    assert CLOSED_BAND[0] < c[0] <= c[1] < CLOSED_BAND[1]
    r, = set(ratio)
    assert r > 0 and F(15, 16) < w[0] <= w[1] < 1
    assert 0 < trace[0] <= trace[1] < CAP and 0 < magnitude[0] <= magnitude[1] < CAP
    p = r*r / (1+r*r)
    cone = trace[0]**2-magnitude[1]**2*w[1]*p
    score = 4*w[0]*(1+r)**2/((1+r*r)*(1+trace[1])**2)-F(196, 25)
    assert cone > 0 and score > 0

    # Lift the radius into the all-tags theorem's signed coordinates.
    scale = crossings["GRID"]
    radial_floor = isqrt(int((1-w[1])*scale**2))
    radial_ceil = isqrt(int((1-w[0])*scale**2)) + 1
    interval = crossings["Interval"]
    last_side = next(row for row in reversed(word) if row != "3")
    signed_h = interval(*magnitude) if last_side == "1" else -interval(*magnitude)
    state = (interval(r), interval(F(radial_floor, scale), F(radial_ceil, scale)),
             interval(*trace), signed_h)
    min_radial_margin = F(1, 4)-state[1].hi
    for row in word:
        state = crossings["step"](state, row, interval(*c))
        r_i, s_i, t_i, h_i = state
        assert r_i.lo > 0 and 0 < s_i.lo <= s_i.hi < F(1, 4)
        assert 0 <= t_i.lo <= t_i.hi < CAP and -CAP < h_i.lo <= h_i.hi < CAP
        min_radial_margin = min(min_radial_margin, F(1, 4)-s_i.hi)
        if row == "1":
            assert t_i.lo > F(1, 200) and h_i.lo > 0
        elif row == "2":
            assert t_i.lo > F(1, 200) and h_i.hi < 0
        else:
            assert t_i.hi < F(1, 1000)
    return {
        "minimum_radial_cap_margin": str(min_radial_margin),
        "initial_physical_cone_margin": str(cone),
        "squared_score_excess_lower_bound": str(score),
    }


def exact_tag(language, word, tag):
    follow = language["follow"]
    states = tuple(range(len(language["TRANSITIONS"])))
    block_map = tuple(follow(word, q) for q in states)
    image = set(block_map)
    assert {block_map[q] for q in image} == image
    assert block_map[tag] == tag and image & language["ACCEPTING"] == {tag}
    assert image == ({10, 14} if tag == 10 else {4, 9})
    prefix = "112" if tag == 10 else "11"
    assert follow(prefix) == tag and all(follow(b, 0) == 0 for b in ("31", "3231", "323131", "21"))
    cuts = [follow(word[:i], tag) for i in range(len(word)+1)]
    return {
        "chronological_block": word,
        "tag": tag,
        "connector_from_tag_0": prefix,
        "block_map_on_tags_0_through_15": block_map,
        "stable_image": sorted(image),
        "aligned_tag_path": cuts,
    }


def address_alignment(period, protocol, entry):
    # Lift the connector and one block, then find a positive Bell frame with
    # an addressed 26-step return from that very frame.
    word = entry["chronological_block"]
    edges = protocol["edges"]
    entry_paths = period["lift"](entry["connector_from_tag_0"]+word, protocol["ident"], edges)
    for frame in sorted(entry_paths.keys() & protocol["stabilizers"]):
        loops = period["lift"](word, frame, edges)
        if frame in loops:
            return {
                "example_entry_rows": entry["connector_from_tag_0"]+word,
                "example_entry_native_addresses": entry_paths[frame],
                "return_native_addresses": loops[frame],
                "aligned_positive_bell_frame_twice_actual_matrix": frame,
            }
    raise AssertionError(f"No one-block positive Bell frame alignment for {word}")
