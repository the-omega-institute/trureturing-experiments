"""Package the exact archived reference of each role with its standalone ABI entry."""
from pathlib import Path
import shutil
import sys

src=Path(__file__).resolve().parent
binary=Path(sys.argv[1]).resolve()
oracle=Path(sys.argv[2]).resolve()
out=Path(sys.argv[3]).resolve()
out.mkdir(exist_ok=True,parents=True)
for name in ("_trureturing_xi_arb.abi3.so","_trureturing_xi_mps.abi3.so","_trureturing_xi_publication.abi3.so","_trureturing_xi_experiment.abi3.so"):
    shutil.copyfile(binary,out/name)
    (out/name).chmod(0o755)
for code,name in (("grid.py","trureturing-xi-quantization-grid"),("command.py","launch.py"),("command.py","trureturing-xi-selftest")):
    shutil.copyfile(src/code,out/name)
    (out/name).chmod(0o755)
shutil.copyfile(oracle,out/"author.pyz")
