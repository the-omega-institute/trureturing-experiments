"""Run the published-checkout pin selections on a CPU-only worker."""
import os
from pathlib import Path
import subprocess
import sys

source = Path(__file__).resolve().parents[1]
runner = Path(sys.argv[1]).resolve()
paths = []
for tool, file in (("xi-quantization-grid", "trureturing-xi-quantization-grid"),
                   ("xi-mps", "_trureturing_xi_mps.abi3.so"),
                   ("xi-publication", "_trureturing_xi_publication.abi3.so")):
    base = source/"tests/profiles"/tool
    args = ["mise", "--quiet", "-C", str(base)]
    spec = "http:trureturing-"+tool
    env = os.environ | {"MISE_TRUSTED_CONFIG_PATHS": str(source), "MISE_CEILING_PATHS": str(source.parent)}
    subprocess.run([*args, "install", spec], env=env, check=True)
    installed = Path(subprocess.check_output([*args, "where",spec],env=env,text=True).strip())
    paths.append(installed/file)

env = os.environ | {"HTTP_PROXY":"http://127.0.0.1:9", "HTTPS_PROXY":"http://127.0.0.1:9", "ALL_PROXY":"http://127.0.0.1:9"}
def run(*args):
    return subprocess.run([runner,*args], env=env, capture_output=True)
success = run(*paths)
sys.stderr.buffer.write(success.stderr)
assert success.returncode == 0 and b"Ran 11 tests" in success.stderr and b"Ran 10 tests" in success.stderr
assert success.stderr.count(b"\nOK\n")==2
assert run(*paths[:2]).returncode==2
failed = run(Path(sys.executable).resolve(), *paths[1:])
assert failed.returncode==1 and b"Ran 11 tests" in failed.stderr and b"FAILED" in failed.stderr
print("11 archived scientific tests and 10 issued component checks passed offline; two refusal paths matched", flush=True)
