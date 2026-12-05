"""Check arbitrary crossings of the common-endpoint Hopf chord at .16."""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ


ROOT = Path(__file__).resolve().parent


def main():
    ctx.prec = 160
    profiles = run_path(str(ROOT / "native-seam-first-hopf-overlap.py"))["profiles"]
    with redirect_stdout(StringIO()):
        registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
        source = run_path(str(ROOT / "native-seam-height-signatures.py"))
    turns = source["hopf"]["spatial"]["orbit"]["turns"]
    bounds = (
        (("-.755", "-.668"), ("-.560", "-.500"), ("-.376", "-.344"), (".654", ".709")),
        (("-.625", "-.601"), ("-.254", "-.240"), ("-.103", ".002")),
    )
    short_bounds, long_bounds = [tuple((arb(low), arb(high)) for low, high in group)
                                 for group in bounds]
    for short_low, short_high in short_bounds:
        for long_low, long_high in long_bounds:
            assert (short_low - long_high).max(long_low - short_high) > arb(".04")
    lower, upper = arb(".15"), arb(".17")
    cells = pairs = 0
    for coefficients in registry["PHASES"]:
        factor = Poly.from_list(coefficients, turns["T"], domain=QQ).monic()
        root, = turns["real_roots"](factor)
        slope = source["cubic_root"](coefficients)
        short, long = registry["matched_routes"](turns, root)
        assert short.keys() <= long.keys()
        for key, short_routes in short.items():
            pairs += len(short_routes) * len(long[key])
            for routes, bands in ((short_routes, short_bounds), (long[key], long_bounds)):
                for route in routes:
                    for length, height, endpoint in profiles(route, slope, source, turns):
                        for index in range(1000):
                            angle = 2 * length * (arb(index) / 1000).union(arb(index + 1) / 1000)
                            harmonics = (1, angle.cos(), angle.sin())
                            chord = (1 - sum(x * y for x, y in zip(endpoint, harmonics))) / 2
                            if chord < lower or chord > upper:
                                continue
                            value = sum(x * y for x, y in zip(height, harmonics))
                            assert any(low < value < high for low, high in bands), value
                            cells += 1
    assert pairs == 128
    print(f"PASS: {pairs} matched pairs and {cells} cells meeting the chord window [.15,.17].")
    print("PASS: arbitrary crossings separate the height reports at error .02.")


if __name__ == "__main__":
    main()
