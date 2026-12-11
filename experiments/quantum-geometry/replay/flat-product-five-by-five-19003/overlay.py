"""Run the pinned historical overlays with bundle-local paths."""

import ast
import json
from pathlib import Path
import sys
from types import ModuleType

HERE = Path(__file__).resolve().parent


class Relocate(ast.NodeTransformer):
    def __init__(self, roots):
        self.roots = roots

    def visit_Call(self, node):
        self.generic_visit(node)
        match node:
            case ast.Call(func=ast.Name(id="Path"), args=[ast.Constant(value=str() as value)]):
                if value.startswith("/"):
                    locations = sorted(self.roots, key=len, reverse=True)
                    for prefix in locations:
                        if value == prefix or value.startswith(prefix + "/"):
                            path = self.roots[prefix] + value[len(prefix):]
                            node.args[0] = ast.copy_location(ast.Constant(path), node.args[0])
                            break
                    else:
                        raise ValueError(f"Unmapped historical path: {value}")
            case ast.Call(func=ast.Attribute(value=ast.Name(id="runpy"), attr="run_path")):
                node.func = ast.copy_location(ast.Name(id="_run_pinned", ctx=ast.Load()), node.func)
        return node


def pinned_loader(bundle):
    index = json.loads((HERE / "relocation.json").read_text())
    roots = {key: str(bundle / value) for key, value in index["historical_roots"].items()}
    code_paths = {bundle / path for path in index["executables"]}

    def execute(path, scope, edits=()):
        source = path.read_text(encoding="utf-8")
        for old, new in edits:
            assert source.count(old) == 1, (path, old)
            source = source.replace(old, new, 1)
        tree = Relocate(roots).visit(ast.parse(source, filename=str(path)))
        scope["_run_pinned"] = run_pinned
        exec(compile(ast.fix_missing_locations(tree), str(path), "exec"), scope)
        return scope

    def run_pinned(filename):
        path = Path(filename)
        if path not in code_paths:
            raise ValueError(f"Unregistered historical code: {path}")
        # runpy returns a snapshot distinct from the functions' globals.
        return execute(path, {"__file__": str(path), "__name__": "<run_path>"}).copy()

    return execute, run_pinned


def main():
    bundle, source, output, workers = sys.argv[1:]
    bundle, output = Path(bundle), Path(output)
    execute, _ = pinned_loader(bundle)

    # Retain the model already loaded from pinned bytes even when the R119
    # verifier inserts the historical model directory into sys.path.
    model = ModuleType("model")
    model.__file__ = str(bundle / "projection/model.py")
    sys.modules["model"] = model
    execute(Path(model.__file__), vars(model))

    # Forked workers pickle the historical verifier's top-level functions.
    # Give them the real __main__ module and place its outputs in scratch.
    verifier = ModuleType("__main__")
    verifier.__file__ = str(output / "verify.py")
    sys.modules["__main__"] = verifier
    sys.argv = [verifier.__file__, "--workers", workers]
    execute(Path(source), vars(verifier))


if __name__ == "__main__":
    main()
