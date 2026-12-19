"""Replay the R157 strict full fixed-mask PPT bound."""
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from io import StringIO
from itertools import pairwise
from json import dumps
from pathlib import Path
from runpy import run_path

WIDTH = Q(1, 10289)
WIDER = Q(1, 10280)
MASK_SHA256 = "0e0f207b76d03989563032fd7105cc42e089a5f1f393fb1b6ea33f55ed18de30"
OUTPUT_SHA256 = "0d229b6850e205abd6b36eeab08353a4e8606b24a028b7e8c696c79c9775087d"

# The retained closed strips after the R157 substitutions, in their own
# F0/(25*width)^2 coordinate. Depth limits apply to the second pass.
REGIONS = (
    ("audit-10280-low.json", WIDER, 22, 1360,
     (Q(0), Q(108), *(Q(i, 4) for i in range(436, 474)), Q(947, 8), Q(237, 2))),
    ("audit-10289-middle.json", WIDTH, 21, 784,
     (Q(473, 4), Q(237, 2), Q(475, 4), Q(119), Q(477, 4),
      Q(955, 8), Q(239, 2), Q(1913, 16), Q(957, 8))),
    ("audit-10289-critical.json", WIDTH, 23, 159,
     (Q(957, 8), Q(1915, 16), Q(479, 4))),
    ("audit-10289-flank.json", WIDTH, 21, 167,
     (Q(479, 4), Q(120), Q(481, 4), Q(241, 2))),
    ("audit-10289-high.json", WIDTH, 21, 194, tuple(Q(i, 4) for i in range(482, 493))),
)


def replay_strip(api, prior, width, strip, max_depth):
    geometry = api["_common_trace_geometry"](width, *strip, projection=True)
    _, d, h, g, k, *_ = geometry
    root = (h, d, Q(0), Q(1))
    evaluate = api["_common_trace_cover"]
    inherited, _, _ = api["_product_overlap_response_hooks"](d, h, g, k, Counter(), Counter())
    splits = {}
    base, margin = evaluate(
        width, *strip, 17, mode="physical",
        on_split=lambda box, depth: splits.setdefault(box, depth), **inherited)
    assert base["checked_area"] and (margin is None or margin > 0)

    frontier = api["_closed_cover_paths"](root, splits)
    open_boxes = {tuple(map(Q, box)) for box in base["unresolved_cells"]}
    closed = [path for box, path in frontier if box not in open_boxes]
    pending = [(box, path) for box, path in frontier if box in open_boxes]
    assert len(closed) == base["leaves"] and len(pending) == base["unresolved"]
    stats = Counter()
    while pending:
        box, path = pending.pop()
        leaf, margin = evaluate(
            width, *strip, 0, mode="physical", cell=box,
            **prior["hooks"](api, geometry, box, stats))
        assert leaf["checked_area"] and leaf["leaves"] + leaf["unresolved"] == 1
        if leaf["leaves"]:
            assert margin is None or margin > 0
            closed.append(path)
        else:
            assert len(path) < max_depth, (width, strip, path)
            pending.extend((child, path + str(bit))
                           for bit, child in enumerate(prior["children"](box, path)))
    prior["check_partition"](root, closed, [])
    return len(closed)


def replay_region(api, prior, region):
    name, width, max_depth, expected_count, endpoints = region
    assert width >= WIDTH
    assert all(a < b for a, b in pairwise(endpoints))
    excluded = sum(replay_strip(api, prior, width, strip, max_depth)
                   for strip in pairwise(endpoints))
    assert excluded == expected_count
    factor = (width / WIDTH)**2
    return dict(file=name, width=width, lo=endpoints[0] * factor, hi=endpoints[-1] * factor,
                strips=len(endpoints) - 1, excluded=excluded)


def check_cover(api):
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    prior = run_path(str(Path(__file__).with_name("flat-product-ppt-10290-cover.py")))
    with redirect_stdout(StringIO()):
        mask = api["check_traded_masked_threshold"]()
        ports = tuple(api["traded_ports"]())
        assert len(ports) == len(set(ports)) == 400
        assert len(mask) == 48 and mask <= set(ports) and len(set(ports) - mask) == 352
        encoded = dumps(sorted((a, b, s, t) for (a, s), (b, t) in mask), separators=(",", ":"))
        assert sha256(encoded.encode()).hexdigest() == MASK_SHA256
        assert api["check_traded_weighted_energy"](mask, WIDTH) == Q(633, 5)
        assert api["check_traded_weighted_energy"](mask, WIDTH, mixed_tie=1) == 371

    # A strip's geometry is shared by its baseline and all local tests.
    geometry = api["_common_trace_geometry"]
    api["_common_trace_geometry"] = lru_cache(maxsize=1)(geometry)
    try:
        regions = [replay_region(api, prior, region) for region in REGIONS]
    finally:
        api["_common_trace_geometry"] = geometry

    assert regions[0]["lo"] == 0 and regions[-1]["hi"] == 123
    assert all(left["lo"] < right["lo"] <= left["hi"] < right["hi"]
               for left, right in pairwise(regions))
    increment = WIDTH - Q(1, 10290)
    assert increment == Q(1, 105873810)
    summary = dict(
        width=WIDTH, strict_lower_bound=f"m_* > {WIDTH}", increment=increment,
        projective_half_widths=[WIDTH, WIDTH / 2], povm_half_widths=[WIDTH / 16, WIDTH / 32],
        covered=[0, 123], regions=regions, strips=sum(row["strips"] for row in regions),
        excluded=sum(row["excluded"] for row in regions))
    output = dumps(summary, default=str, sort_keys=True, indent=2) + "\n"
    assert sha256(output.encode()).hexdigest() == OUTPUT_SHA256
    print(output, end="")
