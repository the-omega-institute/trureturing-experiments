"""Add the tag-8 radius bound to temporary copies of the pinned cover."""
from pathlib import Path


TAG8_BOUND = """        if (origin==8) {
            // Every entry into tag 8 is row 2 from tag 3 or 13.
            // In both phases its aligned input is at most p^2.
            const Range aligned_cap=sq(sq(mobius(e,M)));
            const Range inverse_gain=affine(one/sq(one-e),
                one/sq(one+e*aligned_cap),a[0].share);
            const Range pinch_cap(std::min(scale,(one/inverse_gain).u));
            const Range radius_cap(0,radial(pinch_cap).u);
            if (!intersect(a[0].radius,radius_cap)) {
                ++tag8_radius_cuts;
                return {};
            }
        }
"""


def replace_once(source, old, new):
    assert source.count(old) == 1, old
    return source.replace(old, new)


def write_extended_cover(source_dir: Path, work: Path):
    cover = (source_dir / "cover.cpp").read_bytes().decode("ascii")
    joint = (source_dir / "joint.inc").read_bytes().decode("ascii")

    output_tail = '<< " tail_max=" << tail_max << " pair_cuts=" << pair_cuts'
    cover = replace_once(
        cover, output_tail + " << std::endl;",
        output_tail + '\n              << " tag8_radius_cuts=" << tag8_radius_cuts << std::endl;',
    )
    counter = "std::int64_t pair_cuts=0;\n"
    joint = replace_once(joint, counter, counter + "std::int64_t tag8_radius_cuts=0;\n")
    sweep = "        Range previous_side_ratio=one;\n"
    joint = replace_once(joint, sweep, TAG8_BOUND + sweep)

    (work / "cover.cpp").write_bytes(cover.encode("ascii"))
    (work / "joint.inc").write_bytes(joint.encode("ascii"))
