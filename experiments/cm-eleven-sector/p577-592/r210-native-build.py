"""Build the two current numerical producers using the previously verified SDK."""
from pathlib import Path
import hashlib, json, subprocess, time
B=Path(__file__).parent
sdk=Path('/Library/Developer/CommandLineTools/SDKs/MacOSX26.5.sdk')
assert (sdk/'usr/include/pthread.h').is_file() and (sdk/'usr/include/sched.h').is_file()
rows=[]
for name in ['block-square','fourth-power']:
    source=B/('r210-'+name+'.cpp');binary=B/('r210-'+name)
    assert not binary.exists()
    command=['xcrun','clang++','-O3','-std=c++17','-isysroot',str(sdk),str(source),'-o',str(binary)]
    start=time.monotonic();p=subprocess.run(command,capture_output=True,text=True)
    row=dict(command=command,exit_code=p.returncode,stdout=p.stdout,stderr=p.stderr,
             seconds=time.monotonic()-start,source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
             binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest() if p.returncode==0 else None)
    rows.append(row)
    (B/'r210-native-compile.json').write_text(json.dumps(rows,indent=2)+'\n')
    print(json.dumps(row),flush=True)
    if p.returncode:raise SystemExit(p.returncode)
