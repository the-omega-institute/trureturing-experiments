#!/usr/bin/env python3
"""Certify the first-zero quark mass order obstruction with python-flint 0.9.0."""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
from itertools import accumulate, product
from pathlib import Path
from runpy import run_path
from tempfile import NamedTemporaryFile, TemporaryDirectory
from urllib.request import urlopen

from flint import arb, acb_mat, ctx


SOURCE_COMMIT = "8c1583b9c91997da00c37f48b1fbe24f702a925c"
RAW = (
    "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/"
    f"{SOURCE_COMMIT}/experiments/ch39-omega-research/replay/"
)
SOURCE_SHA256 = """
cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b  ch39-arc-relative-determinant.py
aafe7037b93b3816a3bc6ab663232a5d3f5f9452a27e03b3756c8940092c715c  ch39-charge-matter-determinant-order.py
4fe93361b6a5260275b91f90427e0d61fa86774ac8e9be74606254e8d250bd89  ch39-clocked-pole-current-defect.py
f5f7fbf12fb6ff10e612866249e656e373260cad28747f57e9247f033650e110  ch39-common-loop-winding.py
78077029e3b9613be87e79d0c3678728cd2524671da5379a0cf0f609491a4a9b  ch39-exponential-face-stiffness.py
934d7218507b2f42c714ec5e87d152e8373db9b6d67cfd478939696ac19516ed  ch39-exposed-flavor-response.py
c569130acfcf13c1cfa65fd1403ab087565c8f998a1f59a50a73467c125391ce  ch39-exposed-response-resolution.py
078d6aaf9c5b167a17356ed9e20249e0d3f49b439968e2e79e18e78fe26e35b1  ch39-finite-rh-pivot-mass.py
b81f76e35c397060d32f85b84d83303aa745e4184205cf90d5864b99510e18e8  ch39-first-zero-traceless-flat-completion.py
d24322541f117df1489ad68bbd466e531f704198679677e85bbdff515aef4ec0  ch39-five-charge-rational-populations.py
21292d4560a4f216304308b6bef7e84b6b69a8ccbbcf9cf5328d4854d2a2d22b  ch39-fixed-local-flavor.py
68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045  ch39-four-high-magnetic-targets.py
f26d53a36c5503b13ac598e4790c42023983a0bf779e6ad48ca9dee6cbae07e2  ch39-gauge-flavor-variance.py
9b3e2d4e8968389879607dde205ef31c72578905bb75fb663c77487e73460f07  ch39-gauge-input-cover.py
7dbc4d003cb5fa67a3287872bfb9b6814fdac88643f2b8f84454f38fcec3b9cc  ch39-high-zero-planck-window.py
1aee3c1815638fa0da3b1919b06740e36451fc23bf2e5ee6f7ae3b5136c54015  ch39-joint-path-minimum.py
eca38801377d0aacd404e3a242c4a4a0ac850b1bb7ee255aeab32ed354d92e9d  ch39-local-flavor-arc-count.py
88f1e3c1c6cfd9902235b647cabc1d16401424908809f944bb452f2dd226fb5a  ch39-local-weyl-coordination.py
16ac5c298ab5079303dea2516615a859fe58448623514a7e8095fa6d4674689e  ch39-monopole-free-matching.py
be8c2cc24f747c160c2c051ee44dc8406adf43f456b5dd9a240d13243b249323  ch39-native-center-parity-crossing.py
3f316020358beb8d70c764467653d18e2e9998a940f1e4df86d46ca6d047b098  ch39-native-flavor-eigenaxes.py
5931c4ad8de4db4e7082aa8578e36efb3fab006fc70dee8cdc04a8e2e11b1dae  ch39-native-rh-ray-pvm.py
49d0ce4f2f7255946780515d2cc4e4fbf61093992cfe62a3e0ba50111e2d88b4  ch39-native-shell-higgs-budget.py
57ab29f8e1370c22f56bb3b9777f478bd091b02e41910c7cb2ecf6d34ba2026f  ch39-neutral-clock-star-threshold.py
0cd98d22ceb22dbcc8b572530e6285d139bf96c438006e744510e133ca75cefd  ch39-port-coupling-competition.py
da4051e1f443c91e6596f722dc89c45737a8fc101a3c5b0ddac209f722f464fc  ch39-primitive-pole-arc-readout.py
44c1b140054cbf7c748cde017176e05cd38abd7e2f61e060080dc50a682a572a  ch39-pure-port-direction-window.py
104345a01ef3771b425e24ea187fedf944d99edce7ff2574aa88f432f0009544  ch39-regge-gauge-scale.py
0cbcdf22cce6e834ff4081a21ca7a7f8b2cfd7e213e0c6a7d2f8c55b07ef2a8c  ch39-shell-ckm-schur-gain.py
dbee5ab11587f4704a6c68373a4d764caefa818ddc5a5634c8b5a1bdf99a3dc7  ch39-shell-clock-ckm-blocks.py
9d0a58cc803b4b4ee7f5dc7c1d7577a4a8799bcae646802aa1e3fdaf303ea022  ch39-single-port-ground-selection.py
0be907e9ba2f5264bb3f5b1db770fb38e8fe94bad5c2cc19e49f2ea64d7c7706  ch39-smooth-two-stiffness-crossing.py
ea9e687664c00052b83135c1661efe2eee45e56052f7e6ec6ffd0065b8d83d57  ch39-soft-nonspoke-vector-mode.py
63b9b2b07e94ea63e153c0dfe2d0837a77f567a9fa33d53740a4b96248aef317  ch39-static-flavor-action.py
5ea14f821b7e96268a9d0f1c7c7c5c33840ce769188e0804186868836de7631b  ch39-three-gram-source-flavor.py
81e2315f9385a6b18b685153d365d05d5caac6b3311f822dd8147118b7f5b795  ch39-three-ray-chiral-boundary.py
11d59d36cd49f5a7991021546c3b760fe2bb806dbb199f9560c7bb8540160983  ch39-two-loop-shell-separation.py
aab918d0167d674f7c7a3eae59a9774df6e3d7ff90c74fd9490e22e73eabbee7  ch39-uniform-weak-center.py
1488f4ee32e86abc243741a6acf344ea8af5103a06c53cdf000d01f0b1d1c13a  ch39-unit-seventy-five-crossing.py
"""

# arXiv:2510.01312v2, Table 2, MS-bar Yukawa eigenvalues at 1 TeV.
# Each pair is the printed central value and uncertainty in absolute units.
YUKAWAS = {
    "u": ("0.00000615", "0.00000014"),
    "c": ("0.00311", "0.00005"),
    "t": ("0.8616", "0.0043"),
    "d": ("0.0000135", "0.0000002"),
    "s": ("0.000268", "0.000003"),
    "b": ("0.01401", "0.00009"),
}
UP, DOWN = -4, 2
GRAM_ORDER = ("d1", "u1", "u2", "d2", "d3", "u3")
LIGHT_ORDER = ("d1", "u1", "u2", "d2", "u3", "d3")


def prepare_sources(root):
    root.mkdir(parents=True, exist_ok=True)

    def verify_file(entry):
        digest, name = entry.split()
        path = root / name
        cached = path.exists()
        if cached:
            data = path.read_bytes()
        else:
            with urlopen(RAW + name, timeout=30) as response:
                data = response.read()
        if sha256(data).hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch for {path}")
        if not cached:
            with NamedTemporaryFile(dir=root, delete=False) as output:
                output.write(data)
            Path(output.name).replace(path)

    sources = SOURCE_SHA256.strip().splitlines()
    with ThreadPoolExecutor(max_workers=8) as executor:
        list(executor.map(verify_file, sources))
    print(f"Verified {len(sources)} dependency files at {SOURCE_COMMIT}")


def ordered_levels(matrix):
    roots = matrix.eig(algorithm="rump")
    assert len(roots) == matrix.nrows()
    assert all(root.imag.contains(0) and root.real > 0 for root in roots)
    levels = sorted((root.real for root in roots), key=lambda level: level.mid())
    assert all(left < right for left, right in zip(levels, levels[1:]))
    return levels


def first_zero_spectra(root):
    shell = run_path(str(root / "ch39-three-ray-chiral-boundary.py"))
    gram = run_path(str(root / "ch39-three-gram-source-flavor.py"))
    native = run_path(str(root / "ch39-native-rh-ray-pvm.py"))
    first = run_path(str(root / "ch39-first-zero-traceless-flat-completion.py"))
    hardy_z = run_path(str(root / first["HARDY"]))["hardy_z"]
    ctx.prec = 256
    first["first_zero_phases"](hardy_z)
    tick, denominator = first["HEIGHT_TICK"], first["HEIGHT_DENOMINATOR"]
    height = (arb(tick) / denominator).union(arb(tick + 1) / denominator)

    rays = shell["boundary_sites"]()
    sites = [shell["soft"]["pole"], *rays]
    assert sites == [14, 8, 7, 6]
    frame, _ = gram["family_space"](native["gram_cholesky"](root))
    spectra = {"Gram": {}, "Principal rays": {}, "Spectral cut below 9": {}}
    for charge in (UP, DOWN):
        matrix = shell["laplacian"](charge, height)
        four_sites = acb_mat([[matrix[i, j] for j in sites] for i in sites])
        three_rays = acb_mat([[matrix[i, j] for j in rays] for i in rays])
        spectra["Gram"][charge] = ordered_levels(
            frame.conjugate().transpose() * four_sites * frame
        )
        spectra["Principal rays"][charge] = ordered_levels(three_rays)
        full = ordered_levels(matrix)
        assert full[2] < 9 < full[3]
        spectra["Spectral cut below 9"][charge] = full[:3]
    return spectra


def merged_labels(sectors):
    nodes = [
        (level, f"{sector}{rank}")
        for charge, sector in ((UP, "u"), (DOWN, "d"))
        for rank, level in enumerate(sectors[charge], 1)
    ]
    nodes.sort(key=lambda node: node[0].mid())
    assert all(left[0] < right[0] for left, right in zip(nodes, nodes[1:]))
    return tuple(label for _, label in nodes)


def verify_sorted_identities(labels, increasing):
    up_labels = ("u1", "u2", "u3") if increasing else ("u3", "u2", "u1")
    down_labels = ("d1", "d2", "d3") if increasing else ("d3", "d2", "d1")
    mass_order = labels if increasing else labels[::-1]
    light, heavy = (0, 1) if increasing else (1, 2)
    up_pair, down_pair = (("u1", "u2"), ("d1", "d2")) if increasing else (
        ("u2", "u1"), ("d2", "d1")
    )
    norm_up, norm_down = Fraction(7, 3), Fraction(11, 5)
    # Test every pattern of flat and increasing steps in mass order.
    # The all-increasing case also tests unambiguous flavor assignments.
    for steps in product((0, 1), repeat=len(labels) - 1):
        values = dict(zip(mass_order, (2**k for k in accumulate(steps, initial=0)), strict=True))
        up = sorted(norm_up * values[f"u{i}"] for i in range(1, 4))
        down = sorted(norm_down * values[f"d{i}"] for i in range(1, 4))
        assert up == [norm_up * values[label] for label in up_labels]
        assert down == [norm_down * values[label] for label in down_labels]
        up_ratio = up[heavy] / up[light]
        down_ratio = down[heavy] / down[light]
        assert up_ratio == Fraction(values[up_pair[1]], values[up_pair[0]])
        assert down_ratio == Fraction(values[down_pair[1]], values[down_pair[0]])
        assert up_ratio <= down_ratio
    orientation = "nondecreasing" if increasing else "nonincreasing"
    print(f"  {orientation}: (u,c,t) = {up_labels}, (d,s,b) = {down_labels}")


def verify_yukawas():
    windows = {}
    for flavor, inputs in YUKAWAS.items():
        mid, error = map(Fraction, inputs)
        windows[flavor] = (mid - error, mid + error)
    for sector in ("uct", "dsb"):
        first, second, third = (windows[flavor] for flavor in sector)
        assert 0 < first[0] <= first[1] < second[0] <= second[1] < third[0] <= third[1]
    charm_up = windows["c"][0] / windows["u"][1]
    strange_down = windows["s"][1] / windows["d"][0]
    top_charm = windows["t"][0] / windows["c"][1]
    bottom_strange = windows["b"][1] / windows["s"][0]
    assert charm_up == Fraction(306000, 629) > 486 > 21 > strange_down == Fraction(2710, 133)
    assert top_charm == Fraction(42865, 158) > 271 > 54 > bottom_strange == Fraction(2820, 53)
    for flavor, (low, high) in windows.items():
        print(f"y_{flavor} in [{low}, {high}]")
    print(f"Nondecreasing comparison: y_c/y_u >= {charm_up} > {strange_down} >= y_s/y_d")
    print(f"Nonincreasing comparison: y_t/y_c >= {top_charm} > {bottom_strange} >= y_b/y_s")


def verify(root):
    expected = {"Gram": GRAM_ORDER, "Principal rays": GRAM_ORDER, "Spectral cut below 9": LIGHT_ORDER}
    for name, sectors in first_zero_spectra(root).items():
        labels = merged_labels(sectors)
        assert labels == expected[name]
        assert labels[:4] == ("d1", "u1", "u2", "d2")
        print(f"{name}: {' < '.join(labels)}")
        verify_sorted_identities(labels, increasing=True)
        verify_sorted_identities(labels, increasing=False)
    verify_yukawas()
    print("PASS: first-zero quark mass obstruction in both orientations for all three projections")


def replay(root):
    prepare_sources(root)
    verify(root)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the replay with Python assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, help="reuse or populate a directory of SHA-256 checked inputs")
    args = parser.parse_args()
    if args.cache is None:
        with TemporaryDirectory() as directory:
            replay(Path(directory))
    else:
        replay(args.cache.resolve())
