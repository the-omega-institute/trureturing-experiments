from pathlib import Path
from fractions import Fraction as F
import hashlib,importlib.util,json,os,subprocess,sys,time
B=Path(__file__).parent
env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
spec=importlib.util.spec_from_file_location('r198square',B/'r198-square-check.py')
square=importlib.util.module_from_spec(spec);spec.loader.exec_module(square)
thresholds={'target':str(square.TARGET),'remaining_if_all_pass':149999-496,'rows':[{'p':p,'Gamma_lower':str(square.gamma_lower(p)),'required_arithmetic_upper_strictly_below':str(square.gamma_lower(p)/2-square.TARGET)} for p in range(481,497)]}
(B/'r198-fixed-thresholds.json').write_text(json.dumps(thresholds,indent=2)+'\n')
compiled=[]
for name in ['block-square','fourth-power']:
    cmd=['xcrun','clang++','-O3','-std=c++17','-isysroot','/Library/Developer/CommandLineTools/SDKs/MacOSX26.5.sdk',str(B/f'r198-{name}.cpp'),'-o',str(B/f'r198-{name}')]
    start=time.monotonic();p=subprocess.run(cmd,env=env,capture_output=True,text=True)
    row={'command':cmd,'exit_code':p.returncode,'seconds':time.monotonic()-start,'source_sha256':sha(B/f'r198-{name}.cpp'),'stdout':p.stdout,'stderr':p.stderr}
    if p.returncode==0:row['binary_sha256']=sha(B/f'r198-{name}')
    compiled.append(row)
    (B/'r198-native-compile.json').write_text(json.dumps(compiled,indent=2)+'\n')
    print(name,'compile exit',p.returncode,flush=True)
    if p.returncode:raise SystemExit(p.returncode)
p=subprocess.run([sys.executable,'-u',str(B/'r198-compute-run.py')],env=env)
if p.returncode:raise SystemExit(p.returncode)
p=subprocess.run([sys.executable,'-u',str(B/'r198-independent-Gamma.py')],env=env)
raise SystemExit(p.returncode)
