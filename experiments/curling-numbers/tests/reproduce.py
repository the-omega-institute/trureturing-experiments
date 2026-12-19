"""Compare the public command with the original search and its published controls."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import re
import subprocess
import sys

historical = Path(sys.argv[1]).resolve()
native = Path(sys.argv[2]).resolve()
assert sha256(historical.read_bytes()).hexdigest() == '04a7b33478418124af40789f70c1a23cf7f82715aa318e8dc4a4cad2e0fbe7dd'
counts = [0,1,1,0,1,1,2,4,4,8,14,11,18,30,26,24,40,35,58,69,48,84]
with TemporaryDirectory() as tmp:
    old = Path(tmp)/'curling'
    subprocess.run(['cc','-O3',historical,'-o',old],check=True)
    def compare(*args, status=0):
        output = []
        for binary in (old,native):
            result = subprocess.run([binary,*map(str,args)],capture_output=True)
            assert result.returncode == status, (binary,args,result.stderr)
            output.append((result.stdout,result.stderr))
        assert output[0] == output[1], (args,output)
        return output[0][0]
    compare(status=2)
    for length, expected in enumerate(counts,1):
        assert compare(length) == f'n={length} shard=0/1 words={1<<length} rotten={expected} doubly=0\n'.encode()
    totals = [0,0,0]
    for shard in range(7):
        summary = compare(12,shard,7)
        match = re.fullmatch(rb'n=12 shard=\d+/7 words=(\d+) rotten=(\d+) doubly=(\d+)\n',summary)
        assert match
        totals=[a+int(b) for a,b in zip(totals,match.groups(),strict=True)]
    assert totals == [4096,11,0]
    for length in (35,36):
        # A finite sample at each published frontier using the author's mask convention.
        compare(length,13,(1<<length)//128)
    compare(12,1<<12,9)
    compare(12,7)
    compare(0)
    # The original unsigned C loop can wrap for very large strides. The released
    # command stops after the last in-range word.
    bounded = subprocess.check_output([native,'63','1',str((1<<64)-1)])
    assert bounded.startswith(b'n=63 shard=1/18446744073709551615 words=1 ')
    for args in [('64',),('3','0','0')]:
        refusal = subprocess.run([native,*args],capture_output=True)
        assert refusal.returncode == 2 and refusal.stderr == b'usage: curling n [shard stride]\n'
print('Matched 22 published counts, seven partition shards, two frontier samples and the historical missing-argument refusal.')
