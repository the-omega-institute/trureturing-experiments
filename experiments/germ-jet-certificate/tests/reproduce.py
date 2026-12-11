"""Reproduce both original outputs and verify the file and argument contracts."""
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import json
import subprocess
import sys

historical=Path(sys.argv[1]).resolve()
generator=Path(__file__).resolve().parents[1]/'author/germ_jet_certificate.py'
tracked=historical/'D5/S3/Analytic/GermWindow/GermZeroCertificate.lean'
binary=Path(sys.argv[2]).resolve()

with TemporaryDirectory() as temp:
    root=Path(temp)
    generated={}
    for name,command in [('original',[sys.executable,'-B',generator]),('rust',[binary])]:
        folder=root/name
        folder.mkdir()
        module=folder/'generated.lean'
        metadata=folder/'metadata.json'
        def run(modes,output,report,check=False):
            args=[*command,'--modes',modes,'--output',output,'--metadata',report]
            if check:args.append('--check')
            return subprocess.run(args,cwd=folder,capture_output=True)
        produced=run('0-60',module,metadata)
        assert produced.returncode==0 and not produced.stdout and not produced.stderr,produced.stderr
        assert module.read_bytes()==tracked.read_bytes()
        generated[name]=metadata.read_bytes()
        payload=json.loads(generated[name])
        assert payload['modes']==list(range(61))
        assert [each['v'] for each in payload['per_mode']]==payload['modes']
        assert payload['certified_norm_l1_bound']=='17645257/62500000000000000'
        assert payload['certified_derivative_real_lower']=='1877338029556539187/1000000000000000000'
        changed=folder/'changed.lean'
        changed.write_bytes(module.read_bytes()+b'-- changed\n')
        missing=folder/'missing.lean'
        guard=folder/'previous metadata'
        guard.write_bytes(b'preserve me\n')
        for path,mode,code in [(module,'0-60',0),(tracked,'0-60',0),(changed,'0-60',1),
                               (missing,'0-60',1),(missing,'0-59',2)]:
            result=run(mode,path,guard,True)
            assert result.returncode==code and not result.stdout,(path,result.stderr)
            if code==1:assert f'generated output differs: {path}'.encode() in result.stderr
            assert guard.read_bytes()==b'preserve me\n' and not missing.exists()
        abbreviated=subprocess.run([*command,'--mod','0-60','--out',module,'--met',guard,'--ch'],capture_output=True)
        assert abbreviated.returncode==0 and not abbreviated.stdout and not abbreviated.stderr
        assert guard.read_bytes()==b'preserve me\n'
        assert b'--modes must be exactly 0-60' in run('0-59',module,guard,True).stderr
        print(name,len(module.read_bytes()),sha256(module.read_bytes()).hexdigest(),sha256(metadata.read_bytes()).hexdigest())
    assert generated['original']==generated['rust']
