"""Check two certified chord windows on the matched native routes."""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ


ROOT = Path(__file__).resolve().parent


def window(lower, upper, height_error, short_bounds, long_bounds):
    bands = tuple(tuple((arb(low), arb(high)) for low, high in group)
                  for group in (short_bounds, long_bounds))
    for short_low, short_high in bands[0]:
        for long_low, long_high in bands[1]:
            assert (short_low - long_high).max(long_low - short_high) > 2 * arb(height_error)
    return arb(lower), arb(upper), bands


def main():
    ctx.prec = 160
    profiles = run_path(str(ROOT / "native-seam-first-hopf-overlap.py"))["profiles"]
    with redirect_stdout(StringIO()):
        registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
        source = run_path(str(ROOT / "native-seam-height-signatures.py"))
    turns = source["hopf"]["spatial"]["orbit"]["turns"]
    windows = (
        window(".15", ".17", ".02",
               (("-.755", "-.668"), ("-.560", "-.500"), ("-.376", "-.344"), (".654", ".709")),
               (("-.625", "-.601"), ("-.254", "-.240"), ("-.103", ".002"))),
        window(".145", ".175", ".012",
               (("-.762", "-.660"), ("-.572", "-.487"), ("-.382", "-.339"), (".642", ".719")),
               (("-.629", "-.597"), ("-.254", "-.239"), ("-.122", ".002"))),
    )
    spatial_bands = (
        (("-.771", "-.649"), ("-.584", "-.472"), ("-.388", "-.332"), (".628", ".730")),
        (("-.633", "-.591"), ("-.257", "-.236"), ("-.140", ".002")),
    )
    spatial_low, spatial_high, spatial_bands = window(".14", ".18", "0", *spatial_bands)
    witness_chord = arb(".16")
    witnesses = (
        (("-.736", "-.687"), ("-.535", "-.528"), ("-.363", "-.358"), (".679", ".686")),
        (("-.251", "-.052"),),
    )
    witnesses = tuple(tuple((arb(lo), arb(hi)) for lo, hi in group) for group in witnesses)
    for kind, intervals in enumerate(witnesses):
        for low, high in intervals:
            for other_low, other_high in spatial_bands[1 - kind]:
                assert (low - other_high).max(other_low - high) > arb(".04")
    spatial_count = witness_count = 0
    cells = [0] * len(windows)
    pairs = 0
    for coefficients in registry["PHASES"]:
        factor = Poly.from_list(coefficients, turns["T"], domain=QQ).monic()
        root, = turns["real_roots"](factor)
        slope = source["cubic_root"](coefficients)
        short, long = registry["matched_routes"](turns, root)
        assert short.keys() <= long.keys()
        for key, short_routes in short.items():
            pairs += len(short_routes) * len(long[key])
            for kind, routes in enumerate((short_routes, long[key])):
                for route in routes:
                    assert route[0] == turns["START"]
                    assert turns["hopf_key"](route[-1], factor) == key
                    assert turns["overlap"](route[-1], route[-1]) == turns["SCALE"]
                    for leg, (length, height, endpoint) in enumerate(profiles(route, slope, source, turns)):
                        if leg == 0 or leg == len(route) - 2:
                            assert (1 - endpoint[0] - endpoint[1]) / 2 > arb(".16")
                        for index in range(1000):
                            angle = 2 * length * (arb(index) / 1000).union(arb(index + 1) / 1000)
                            harmonics = (1, angle.cos(), angle.sin())
                            chord = (1 - sum(x * y for x, y in zip(endpoint, harmonics))) / 2
                            if chord < spatial_low or chord > spatial_high:
                                continue
                            value = sum(x * y for x, y in zip(height, harmonics))
                            assert any(low < value < high for low, high in spatial_bands[kind]), value
                            spatial_count += 1
                            possible_witness = not (chord < witness_chord or chord > witness_chord)
                            if possible_witness and (kind == 0 or leg == len(route) - 2):
                                assert any(low < value < high for low, high in witnesses[kind]), value
                                witness_count += 1
                            for w, (lower, upper, bands) in enumerate(windows):
                                if chord < lower or chord > upper:
                                    continue
                                assert any(low < value < high for low, high in bands[kind]), value
                                cells[w] += 1
    assert pairs == 128
    print(f"PASS: {pairs} matched pairs. Window [.15,.17]: {cells[0]} cells at height error .02.")
    print(f"PASS: enlarged window [.145,.175]: {cells[1]} cells at height error .012.")
    print(f"PASS: spatial separation .04 from {spatial_count} window cells and "
          f"{witness_count} exact-chord witness cells.")


if __name__ == "__main__":
    main()
