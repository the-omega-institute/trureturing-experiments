"""Execute the original Make settings against the released dependencies on a fresh checkout."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import fcntl,json,os,shutil,subprocess,sys

artifact, old_make, paper, mode = sys.argv[1:]
library=Path(artifact).resolve()
root_code=Path(__file__).resolve().parents[1]
paper=Path(paper).resolve();old_make=Path(old_make).resolve()
assert sha256(paper.read_bytes()).hexdigest()=="cf8220d31dd7f878e0381b50527198868669ad9e485bdead5618597662817806"
published=json.loads(paper.read_text().split("```json\n")[1].split("\n```")[0])
with TemporaryDirectory(prefix="actual-xi-integrated-") as working:
    temp=Path(working);repo=temp/"math";repo.mkdir();installed=temp/"distribution";installed.mkdir()
    shutil.copytree(root_code/"tests/profiles",repo/"Meta")
    for file in ("launch.py","report-schema.json"):shutil.copy(root_code/file,installed/file)
    shutil.copy(library,installed/"_trureturing_xi_experiment.abi3.so")
    original=old_make.read_text();command,=[s for s in original.splitlines() if 'python "$(HERE)/scripts/agent/xi_quantization.py"' in s]
    settings=[s for s in original.splitlines() if s.startswith("XI_") and " ?=" in s]
    (repo/"Makefile").write_text("\n".join(settings)+"\nxi-quantization:\n"+command.replace('"$(HERE)/scripts/agent/xi_quantization.py"','"$(XI_ENTRY)"')+"\n")
    subprocess.run(["git","init","-q",repo],check=True);subprocess.run(["git","-C",repo,"add","."],check=True)
    subprocess.run(["git","-C",repo,"-c","user.name=Experiment","-c","user.email=experiment@localhost","commit","-qm","Reconstruct the archived actual-xi Make target"],check=True)
    shared=temp/"shared";shared.mkdir();state=temp/"run";target=temp/"report.md"
    env=os.environ|{"MISE_TRUSTED_CONFIG_PATHS":str(repo),"MISE_CEILING_PATHS":str(repo.parent),"MISE_YES":"1","MISE_QUIET":"1","GPU5040_SHARED_ROOT":str(shared)}
    command=["make","--no-print-directory","xi-quantization","XI_ENTRY="+str(installed/"launch.py"),"XI_MODE="+mode,"XI_REPORT="+str(target),"XI_STATE="+str(state)]
    def call(*opts):
        return subprocess.run([*command,*opts],cwd=repo,env=env,capture_output=True)
    with (shared/"gpu-verifier.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        busy=call();assert busy.returncode and b"another worker or verifier holds lock" in busy.stderr,busy.stderr[-500:]
    for option,error in (("XI_FIRST=0",b"range/chunk outside"),("XI_PRECISION=127",b"unsupported precision/digits"),("XI_STATE="+str(repo/"state"),b"runtime files must be external")):
        refused=call(option);assert refused.returncode and error in refused.stderr
    def installed_component(profile, name, file):
        cmd = ["mise", "--quiet", "-C", str(repo/"Meta"/profile)]
        subprocess.run([*cmd, "install", "http:"+name], env=env, check=True)
        location = subprocess.check_output([*cmd, "where", "http:"+name], env=env, text=True).strip()
        return Path(location)/file
    grid = installed_component("xi-quantization-grid", "trureturing-xi-quantization-grid", "trureturing-xi-quantization-grid")
    writer = installed_component("xi-publication", "trureturing-xi-publication", "_trureturing_xi_publication.abi3.so")
    subprocess.run([sys.executable, "-IB", root_code/"tests/interrupted.py", library, grid, writer, paper], check=True)
    result=call();assert result.returncode==0,(result.stdout[-800:],result.stderr[-1200:])
    summary=json.loads(result.stdout.splitlines()[-1]);record=json.loads(Path(summary["runtime_record"]).read_bytes())
    snapshot=json.loads(target.read_text().split("```json\n")[1].split("\n```")[0])
    assert record["status"]=="complete" and snapshot["status"]=="publication_unconfirmed"
    for key in ("rational_intervals_a_b_d","input_certification","coverage","exact_counts","classification_sha256","controls","tail","witnesses","gpu_comparisons","schur_reconstruction_identity_checked_count"):
        expected=published[key]
        if mode=="cpu" and key=="gpu_comparisons":expected=None
        if mode=="cpu" and key=="controls":expected={m:{k:v for k,v in item.items() if k!="mps"} for m,item in expected.items()}
        assert record[key]==snapshot[key]==expected,key
    fail=call("XI_FIRST=200","XI_LAST=200","XI_REPORT="+str(repo/"misplaced.md"));failed=json.loads(fail.stdout.splitlines()[-1])
    assert fail.returncode and failed["mathematical_status"]=="complete" and failed["status"]=="publication_failed" and not (repo/"misplaced.md").exists()
    assert not any((repo/p).exists() for p in ("tools","Meta/tools-release.json","build/tools-releases"))
    print(json.dumps(dict(mode=mode,rows=summary["coverage"]["classified_count"],sha256=summary["classification_sha256"],producer=sha256(library.read_bytes()).hexdigest(),admission_rejections=4,publication_refusal=1)))
