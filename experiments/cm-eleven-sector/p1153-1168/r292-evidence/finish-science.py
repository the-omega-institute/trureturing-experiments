"""Join completed science by its durable receipt, then postprocess once."""
from pathlib import Path
import hashlib
import json
import os
import subprocess
import sys
import time

B = Path(__file__).parent
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
original = json.loads((B/'science-terminal.json').read_text())
assert original['status'] == 'complete' and original['exit_code'] == 0
assert not (B/'postprocess-terminal.json').exists(), 'Read the original result; do not replay.'
start = time.monotonic()
steps = []
commands = [
    ['postprocess-science.py'],
    ['concave-tent.py', 'r292-fourth-certificates.json', 'affine-weight.json',
     'concave-tent-native.json'],
]
for args in commands:
    cmd = [sys.executable, *[str(B/p) for p in args]]
    stem = Path(args[0]).stem
    before = sha(B/args[0])
    then = time.monotonic()
    with (B/(stem+'-run.stdout')).open('w') as out, (B/(stem+'-run.stderr')).open('w') as err:
        p = subprocess.run(cmd, stdout=out, stderr=err,
                           env=dict(os.environ, PYTHONDONTWRITEBYTECODE='1'))
    row = dict(command=cmd, exit_code=p.returncode, seconds=time.monotonic()-then,
               source_sha256=before, source_unchanged=sha(B/args[0]) == before,
               stdout_sha256=sha(B/(stem+'-run.stdout')),
               stderr_sha256=sha(B/(stem+'-run.stderr')))
    steps.append(row)
    print(json.dumps(row), flush=True)
    if p.returncode or not row['source_unchanged']:
        result = dict(status='failed', exit_code=p.returncode or 1, steps=steps,
                      seconds=time.monotonic()-start)
        (B/'postprocess-terminal.json').write_text(json.dumps(result, indent=2)+'\n')
        print((B/(stem+'-run.stderr')).read_text()[-3000:])
        raise SystemExit(result['exit_code'])
result = dict(status='complete', exit_code=0, steps=steps,
              seconds=time.monotonic()-start)
(B/'postprocess-terminal.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result), flush=True)
