"""Freeze the original tests and their oracle from the exact mathematical commit."""
from hashlib import sha256
from pathlib import Path
import sys
from zipfile import ZipFile, ZipInfo

base = Path(sys.argv[1]).resolve()
output = Path(sys.argv[2])
expected = {
    "test_xi_quantization.py": "36f8002ae7c167cf626553eacf5c3feeb31791e99195b57f49c67fb836fb16df",
    "xi_quantization.py": "6bd7295216e998874ff2b9f47e7145f4224f0a7547e630d0157a295d10089a1d",
    "gpu5040/state_store.py": "a1eda747e24ea792caac30da136e85ba0beac6dc6f08d53880624b8ac6b1f03a",
}
prefix = "reference/tools/scripts/agent/"
if __name__ == "__main__":
    with ZipFile(output, "w") as archive:
        def add(name, content):
            archive.writestr(ZipInfo(name, (1980, 1, 1, 0, 0, 0)), content)
        for name, digest in expected.items():
            content = (base/name).read_bytes()
            if sha256(content).hexdigest() != digest:
                raise ValueError("unexpected historical source " + name)
            add(prefix+name, content)
        add(prefix+"gpu5040/__init__.py", b"")
        add("__main__.py", b"""import sys, unittest
sys.path.insert(0, sys.argv[0] + "/reference/tools/scripts/agent")
import test_xi_quantization
suite = unittest.defaultTestLoader.loadTestsFromModule(test_xi_quantization)
if suite.countTestCases() != 11:
    raise RuntimeError("original scientific test inventory changed")
sys.exit(not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful())
""")
