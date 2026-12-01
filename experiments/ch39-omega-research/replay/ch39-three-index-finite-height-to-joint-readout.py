"""Certify three absolute indices, then replay the original raw-mirror readouts."""

import ast
import builtins
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
from types import SimpleNamespace

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
PUBLIC = "96b9379aba5bda8223d5ba867742676bfbe84eb7"
FORECAST = "raw-mirror-enriched-4194305-forecast"
MODEL_SHA256 = "989efb6e4f17c22319f5d5aba16c29bb705200549c639d4aa939b0bc539564c6"
SOURCE_SHA256 = {
    "ch39-4194321-actual-joint-continuation.py": "c6a52936fb83de7f5aa241619c63f1429f0fc9a8d9fc5330be92a9453eb9ff1a",
    "ch39-actual-clock-square-roots.py": "239873e08878c5f59ed465c5d4f3480658d7258008c0005c00b281f57ccd5c80",
    "ch39-affine-scale-two-loop.py": "b8c394e8108494c6b9ee24c2b3e562f42be27c3c1bb89f2d28f32370ce338995",
    "ch39-all-phase-light-tower-floor.py": "6c80927f55e44328aa5ebdf8b437c483c8ecb942f12211990bf8a24f34a3daee",
    "ch39-all-strength-gauge-root-continuation.py": "c62f320033114cf22f5e206c8549b021f40a841f90b170919b1f9b9f4a21dfc7",
    "ch39-all-strength-gauge-root-neighborhood.py": "93580c04e6167f9355f811d39cca96c101b8716c72cd5ef36bf72eb13f70076e",
    "ch39-arc-relative-determinant.py": "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b",
    "ch39-charged-down-branches.py": "463938346680103e3efa7547696f9eb6ec2cc24e809a55827e9aec1be5e3c1c7",
    "ch39-charged-unification-decade.py": "6369858b23e856626b592c92e98d7ae019f978119477c1f35bd7a8cb186d50d5",
    "ch39-closed-down-transverse-roots.py": "03a77b41f7d4efb1d08d9a62db1b2ad02b66d34e9ebea94652623d2ea2a1cca2",
    "ch39-closed-down-two-loop-crossing.py": "26d05279b920932044cfc1cf36f9abef8d849fded737198d9428361b3291728d",
    "ch39-closed-five-link-three-clock38.py": "a7696c4b71136c6e4a59c705806fadef42e7afe42780f6aa90033aab09605fb1",
    "ch39-closed-five-link-three-patches.py": "f536462b52ae922d4081c44b227eade6eeeb2c360874742aac9b28bba686dc12",
    "ch39-continuum-arc-two-loop.py": "931d4a0879c53f5591f036128d8e381e5160edd90b23bb0a664d04ca3d49acb3",
    "ch39-continuum-charged-running.py": "889ac1104d17307c8a08b881c291c56a56e04de145b28da9e7d33b2c3f579640",
    "ch39-equal-determinant-two-loop.py": "0c01ea196b0b2849197f5c310172e1079d04d5900e5b1753a99afd151ff67d4b",
    "ch39-fifth-root-index-torus.py": "78c5376530238712db750bb159a6d01de3422c4ad34ac2d91778df73b185f5e5",
    "ch39-finite-phase-label-gauge.py": "b19539e0544bca37d6b8d0c9ca2fe79066273187aca1a08ffef869a543d7b847",
    "ch39-flavour-symmetry-gap.py": "bfc33ba61b9a55088cdb2018405986e2f63d34ba9969fd3f66289afdff4f6990",
    "ch39-free-reference-candidate-magnetic-index.py": "1445cec6836c1adf2080edeba32ee6f5a06746ec8375b7b50640783c9ccb8328",
    "ch39-free-reference-chiral-gauge.py": "8a28264ba1ac774c36c95e29b42bedf97e4ac44206c243600fefb1cd2c0b54c5",
    "ch39-full-index-three-local-patches.py": "aade421b02533957a698a45f151e6cdd815b9cd246293e5040d53b088e84eedf",
    "ch39-gauge-density-projection-compensated.py": "d623fbf42e76f5dd7f6e750702c30ae1a9c2edb7948bf1e20d6bc3e8fa3d0292",
    "ch39-global-density-gauge-exclusion-area.py": "5115bf6a99fb4cf120bf5a86582c63c41f6f05cdd27523a68c18e3369270a738",
    "ch39-joint-gauge-chiral-index-area.py": "adc0a5af41837c3324734395e1f8616031bc50073bcdfc1cfa8a06bea339a237",
    "ch39-light-yukawa-full-magnetic-rectangles.py": "bc4cf51fffac80a062daf363561473ba775498501b47d489771d5343cc81a250",
    "ch39-light-yukawa-magnetic-targets.py": "eb962ae1bfddc446e89c88b872428d2b1bc3801f79dfd2e2baf3fcb92bc4bbfc",
    "ch39-local-weyl-coordination.py": "88f1e3c1c6cfd9902235b647cabc1d16401424908809f944bb452f2dd226fb5a",
    "ch39-native-color-masses.py": "56f4035c48dd1dd184537b5e54ab577c87505079b83e0683557ab2a7f4a25b39",
    "ch39-one-doubled-replica-full-feedback.py": "0689c10a31cc43f04d367dea58a6cb18b75d6de24db1701c300ca2a3260a937b",
    "ch39-prime-hardy-gram-gauge.py": "a9b250a24ba140cce58d825666d2c570f6b0349571c05c125cda6b590fc08e28",
    "ch39-prime-only-thousand-gauge.py": "a766dcff91eb55e773e7cfd21717fef97437b7c58ab68258c87b64353041b0ff",
    "ch39-raw-mirror-amplitude-gauge-meetings.py": "eca61b7fc3a3ceb039d2fd76663dd72567e14bdb3d1ce7d4ebd852d2a9293db4",
    "ch39-raw-mirror-enriched-4194305-forecast.py": "c69ebf5fc58bde0087a5aaea44fbbb773c1272e120a0bed6e065da05fdeddfcb",
    "ch39-refined-340-gauge.py": "c9d4be61dd8cdafc764999419e6722ee4bfb495d0ebb6b7a8f2d196d33657acc",
    "ch39-refined-first-mass.py": "8abf7d04358b85755f93d2b44bc0f2b0ca97a0c23a2c596cb7802e0a15e81550",
    "ch39-refined-nine-thresholds.py": "01cf661ef8146dc4ebe0c09a40123972be6fa8168396e0d146199ccfd203857c",
    "ch39-rh-driven-local-index-certificate.py": "524caca70a954c863af95b3c0fe6ca70a48469f346463f933fa7df7b0442ea80",
    "ch39-rh-driven-local-index-search.py": "d510f1a2fceb51e51ae926b448ef0a875a53ed4fae023e24e512c2ec60e71f02",
    "ch39-self-reference-global-joint.py": "ff2376dcc87e1cd7c94ca852a287566953ee58a01b478a2cee17de5a1ebb73a0",
    "ch39-sharp-gauge-taylor.py": "106ae2da664de410cc5195f846986ac21bb07e1c569b5409416aa1c102733727",
    "ch39-six-moving-thresholds.py": "0e5a7683f69131c9d766018af07b9e3e0e610ae5238e35bc889b1c5f14efef89",
    "ch39-two-actual-zeros-finite-dirichlet-count.py": "9b399338658c1347e560eaa5d153dbc228f433443c85499694596a50bd944e20",
    "ch39-two-arc-dilation-cutoffs.py": "1e19e691964f5e6c46946ed366a929a565936a7612f6783060bdeadd5ad8a2fc",
    "ch39-two-loop-shell-separation.py": "11d59d36cd49f5a7991021546c3b760fe2bb806dbb199f9560c7bb8540160983",
    "ch39-unit-gauge-root-index-range-zero.py": "2cb9c0ec272e47ebe0fee5b7b099b0596892a38285f35aa919eb34130035edbd",
    "ch39-unit-joint-residual-exclusion.py": "f6eee91d16784fb8ca78b4eb762eb48137c7ab06033d1f52bad743e129a97475",
    "ch39-weyl-full-clock-endpoint.py": "81a691e593868ed9251c323fc79de37e2719a0102360a81c602867feb2c46956",
    "ch39-weyl-two-zero-clocks.py": "e345fb12f6341f689c4abe94277c760fefb3d2d1e855aaf1d1f4359524b52aaa",
}
REFERENCE = 35
TARGETS = (99596, 4194321)
HEIGHT_BITS = 40
SCALE = 10**12
ORACLES = {
    "zeta", "zeta_zero", "zeta_zeros", "zeta_nzeros", "zetazero", "zetazeros",
    "nzeros", "hardy_z", "siegelz", "gram_point", "grampoint",
}


def reject_oracle():
    raise RuntimeError("Oracle access in the finite replay")


class GuardOracles(ast.NodeTransformer):
    """Leave finite calculations intact and fail on evaluation of an oracle name."""

    def visit_Name(self, node):
        if isinstance(node.ctx, ast.Load) and node.id in ORACLES:
            return self.trap(node)
        return node

    def visit_Call(self, node):
        if isinstance(node.func, ast.Name) and node.func.id == "hardy":
            return self.trap(node)
        return self.generic_visit(node)

    def visit_Attribute(self, node):
        if isinstance(node.ctx, ast.Load) and node.attr in ORACLES:
            return self.trap(node)
        return self.generic_visit(node)

    @staticmethod
    def trap(node):
        return ast.copy_location(ast.Call(ast.Name("_reject_oracle", ast.Load()), [], []), node)


class PublicSources:
    """Verify local bytes and route all nested replay loads through the same guard."""

    def __init__(self):
        self.digests = {}
        self.reference_height = None

    def source(self, path):
        assert path == HERE / path.name and path.is_file() and not path.is_symlink(), path
        data = path.read_bytes()
        digest = sha256(data).hexdigest()
        assert digest == SOURCE_SHA256[path.name], path.name
        self.digests[path.name] = digest
        return ast.parse(data, filename=str(path))

    def imports(self, name, globals=None, locals=None, fromlist=(), level=0):
        if name == "runpy":
            return SimpleNamespace(run_path=self.run_path)
        assert not name.startswith("ch39-")
        return builtins.__import__(name, globals, locals, fromlist, level)

    def run_path(self, path):
        path = Path(path)
        body = self.source(path).body
        if path.name == "ch39-finite-phase-label-gauge.py":
            unused = ast.parse(
                'prime = run_path(str(here / "ch39-prime-only-thousand-gauge.py"))'
            ).body[0]
            statement, = [node for node in body if ast.dump(node) == ast.dump(unused)]
            body.remove(statement)
        if path.name == "ch39-arc-relative-determinant.py":
            original = ast.parse("h0 = acb.zeta_zero(35).imag").body[0]
            index, = [i for i, node in enumerate(body) if ast.dump(node) == ast.dump(original)]
            body[index] = ast.parse("h0 = _certified_reference_height").body[0]
            assert self.reference_height is not None
            return self.execute(path, body, {"_certified_reference_height": self.reference_height})
        return self.execute(path, body)

    def execute(self, path, body, bindings=None):
        scope = {
            "__file__": str(path), "__name__": "<finite-replay>",
            "__builtins__": dict(vars(builtins), __import__=self.imports),
            "_reject_oracle": reject_oracle,
        }
        if bindings:
            scope.update(bindings)
        module = ast.Module(body, [])
        tree = ast.fix_missing_locations(GuardOracles().visit(module))
        exec(compile(tree, str(path), "exec"), scope)
        return scope

    def load(self, stem):
        return self.run_path(HERE / f"ch39-{stem}.py")

    def selected_functions(self, path, names, bindings):
        body = [node for node in self.source(path).body
                if isinstance(node, ast.FunctionDef) and node.name in names]
        assert {node.name for node in body} == set(names)
        return self.execute(path, body, bindings)

    def readouts(self, reference_height):
        self.reference_height = reference_height
        path = HERE / f"ch39-{FORECAST}.py"
        body = self.source(path).body
        selected = {"PINNED_READOUT_SOURCES", "CHORDS"}
        constants = [n for n in body if isinstance(n, ast.Assign)
                     and isinstance(n.targets[0], ast.Name) and n.targets[0].id in selected]
        functions = [n for n in body if isinstance(n, ast.FunctionDef)
                     and n.name in {"angular_slopes", "unique_floor", "ticks_bounds"}]
        cls, = [n for n in body if isinstance(n, ast.ClassDef) and n.name == "Readouts"]
        cls.body = [n for n in cls.body if isinstance(n, ast.FunctionDef) and n.name in {
            "__init__", "inertia_with_fallback", "spectra", "magnetic_label"}]
        init, = [n for n in cls.body if n.name == "__init__"]
        original = ast.parse(
            "left, right = (arb(v)/2**24 for v in REFERENCE_ENDS)\n"
            "reference = acb.zeta_zero(35)\n"
            "assert reference.real == arb(1)/2 and left < reference.imag < right\n"
            "self.reference = self.spectra(reference.imag)\n"
        ).body
        expected = [ast.dump(node) for node in original]
        start, = [i for i in range(len(init.body)-3)
                  if [ast.dump(node) for node in init.body[i:i+4]] == expected]
        assert [arg.arg for arg in init.args.args] == ["self", "sources"]
        init.args.args.append(ast.arg("reference_height"))
        init.body[start:start+4] = ast.parse(
            "self.reference = self.spectra(reference_height)"
        ).body
        counter_import, = [n for n in body if isinstance(n, ast.ImportFrom)
                           and n.module == "collections" and any(a.name == "Counter" for a in n.names)]
        scope = self.execute(path, [counter_import, *constants, *functions, cls], {
            "acb": acb, "arb": arb, "ctx": ctx,
            "selected_functions": self.selected_functions,
        })
        bundle = sha256()
        for stem in scope["PINNED_READOUT_SOURCES"]:
            filename = f"ch39-{stem}.py"
            self.source(HERE / filename)
            bundle.update(filename.encode("ascii") + b"\0" + bytes.fromhex(self.digests[filename]))
        assert bundle.hexdigest() == MODEL_SHA256
        return scope["Readouts"](HERE, reference_height)


# The two target counting windows are published in the finite Dirichlet replay.
# The reference window comes from the public raw-mirror replay. All three
# central words are proposals. The signs at their exact cell faces decide.
COUNT_WINDOWS = {
    35: (24, 1876945321, 1876945322),
    99596: (40, 82079084605175118, 82079084638729550),
    4194321: (40, 2459232038260830954, 2459232038262928106),
}
WORD_PROPOSALS = {
    35: 123007488618580,
    99596: 82079084616055210,
    4194321: 2459232038261786927,
}


def certify_heights(finite):
    with ctx.workprec(128):
        pi = arb.pi()
        bernoulli = finite["bernoulli_numbers"](2*finite["EM_ORDER"])
        assert finite["DENOMINATOR"] == 2**HEIGHT_BITS
        cells, records = {}, {}
        for index, (bits, left, right) in COUNT_WINDOWS.items():
            ends = (left << (HEIGHT_BITS-bits), right << (HEIGHT_BITS-bits))
            counts = [finite["certify_endpoint"](v, bernoulli, pi) for v in ends]
            assert [row["count"] for row in counts] == [index-1, index]
            assert counts[0]["hardy_sign"] * counts[1]["hardy_sign"] == -1
            word = WORD_PROPOSALS[index]
            faces = (2*word-1, 2*word+1)
            assert 2*ends[0] < faces[0] < faces[1] < 2*ends[1]
            height_bounds = [arb(v)/2**(HEIGHT_BITS+1) for v in faces]
            signs = []
            for height, counted in zip(height_bounds, counts, strict=True):
                cutoff, em_error, moment_error, evaluate = finite["along_horizontal"](
                    height, bernoulli, pi)
                value = acb(0, finite["theta"](height, bernoulli, pi)).exp()*evaluate(arb(0))
                sign = counted["hardy_sign"]
                assert value.imag.contains(0) and sign*value.real > 0
                signs.append({
                    "sign": sign, "hardy_e20": finite["scaled_interval"](value.real, 10**20),
                    "cutoff": cutoff,
                    "em_error_upper_e24": finite["scaled_interval"](em_error, 10**24)[1],
                    "moment_error_upper_e24": finite["scaled_interval"](moment_error, 10**24)[1],
                })
            cells[index] = height_bounds[0].union(height_bounds[1])
            records[index] = {
                "absolute_index": counts[1]["count"], "multiplicity": 1,
                "count_guard_denominator_bits": HEIGHT_BITS, "count_endpoints": counts,
                "nearest_word": word, "word_fraction_bits": HEIGHT_BITS,
                "cell_face_numerators": faces, "cell_face_denominator_bits": HEIGHT_BITS+1,
                "cell_face_sign_proofs": signs,
            }
        return cells, records


# The two local boxes are the published rational trial boxes, in 10^-12 units.
FACES_99596 = ((-414000000000, -401000000000), (28160000000000, 28520000000000))


def certify_readouts(sources, cells):
    model = sources.readouts(cells[REFERENCE])
    continuation = sources.load("all-strength-gauge-root-continuation")
    gauge_source = sources.load("4194321-actual-joint-continuation")
    proof = gauge_source["GaugeProof"](model, continuation)
    bounds = model.raw["bounds"]
    faces = {99596: FACES_99596, 4194321: gauge_source["RAW_FACES"]}
    assert model.arcs.first_pole > model.raw["HEAVY_TEST"]
    targets = {}
    for index in TARGETS:
        height = cells[index]
        levels = model.spectra(height)
        table, thresholds = model.raw["threshold_table"](model.gauge, model.reference, levels)
        outer, root = proof.complete_count(table, faces[index], arb(0).union(1), steps=512)
        jacobian = root["uniqueness"]["preconditioned_derivatives_e12"]
        (a, b), (c, d) = [[(arb(lo)/SCALE).union(arb(hi)/SCALE) for lo, hi in row]
                          for row in jacobian]
        determinant = a*d-b*c
        assert determinant > 0
        _, endpoint = proof.endpoint(table, outer, steps=4096)
        unit_index, magnetic = model.magnetic_label(height.mid(), height)
        assert unit_index == 3 and magnetic["cell_wilson_gap_lower_e12"] > 0
        half = 2*13**4
        targets[index] = {
            "gauge": root["closed_window_root_count"], "F1": unit_index, "joint": 1,
            "strength": [0, 1], "thresholds": thresholds,
            "target_log_mass_by_rank_e12": [bounds(row) for row in levels],
            "preconditioned_reduced_jacobian_det_e12": bounds([determinant])[0],
            "original_closed_window_root_proof": root, "t1": endpoint,
            "unit_magnetic": {**magnetic,
                              "full_inertia_zero_negative_positive": [0, half+unit_index, half-unit_index]},
        }
    return {
        "charge_order": model.raw["CHARGES"], "tower_copies": {"reference": 1, "target": 12},
        "spectral_probe_energies": [0, model.raw["HEAVY_TEST"]],
        "certified_negative_inertia_per_charge_at_probes": [[0, 9]]*5,
        "first_dirichlet_pole_e9": bounds([model.arcs.first_pole], 10**9)[0],
        "reference_log_mass_by_rank_e12": [bounds(row) for row in model.reference],
        "original_parameter_window_e12": bounds(model.gauge.window),
        "targets": targets,
    }


def replay():
    ctx.prec, ctx.threads = 160, 1
    sources = PublicSources()
    heights, records = certify_heights(sources.load("two-actual-zeros-finite-dirichlet-count"))
    readouts = certify_readouts(sources, heights)
    assert sources.digests == SOURCE_SHA256
    return {
        "experiment": "ch39-three-index-finite-height-to-joint-readout",
        "public_sources_commit": PUBLIC, "public_readout_bundle_sha256": MODEL_SHA256,
        "source_sha256": sources.digests, "height_certificates": records, "readout": readouts,
        "RH_used": False, "scope": "retrospective; two target cells in the fixed raw-mirror model",
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    print(json.dumps(replay(), sort_keys=True, separators=(",", ":"), allow_nan=False))
