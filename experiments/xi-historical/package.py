"""Create a distinct rollback asset for each public interface."""
from pathlib import Path
import sys,tarfile

members = {
    "xi-arb": ["_trureturing_xi_arb.abi3.so"],
    "xi-quantization-grid": ["trureturing-xi-quantization-grid"],
    "xi-mps": ["_trureturing_xi_mps.abi3.so"],
    "xi-publication": ["_trureturing_xi_publication.abi3.so"],
    "xi-experiment": ["_trureturing_xi_experiment.abi3.so", "launch.py"],
    "xi-selftest": ["trureturing-xi-selftest"],
}
if __name__=="__main__":
    distribution, output = (Path(s).resolve() for s in sys.argv[1:3])
    platform = sys.argv[3]
    output.mkdir(exist_ok=True)
    for tool, files in members.items():
        with tarfile.open(output/("trureturing-"+tool+"-"+platform+".tar.gz"),"w:gz") as archive:
            for file in ["author.pyz", *files]:
                archive.add(distribution/file,arcname=file,recursive=False)
