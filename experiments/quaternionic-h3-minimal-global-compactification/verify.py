#!/usr/bin/env python3
"""Run the exact wide cone and global residual replay; fixtures are compressed text."""
from pathlib import Path
from fractions import Fraction as F
import base64,gzip,hashlib,json,tempfile,subprocess,sys
from jan02_mub_compact_partition import run_compact
from jan02_mub_compact_refine import main as refine
here=Path(__file__).resolve().parent
def raw(name):
    return gzip.decompress(base64.b64decode((here/name).read_bytes()))
def sha(b):
    return hashlib.sha256(b).hexdigest()
def canonical(data):
    rows=[]
    for box,ss in data:
        ix=[F(q[0])*32/(F(12,5) if j==2 else 1) for j,q in enumerate(box)]
        assert all(z.denominator==1 and 0<=z<32 for z in ix)
        assert all((F(q[1])-F(q[0]))*32==(F(12,5) if j==2 else 1) for j,q in enumerate(box))
        mask=sum(1<<((a==1)*2+(b==1)) for _,a,b in ss)
        rows.append([*map(int,ix),mask])
    return ('\n'.join(','.join(map(str,row)) for row in sorted(rows))+'\n').encode()
def decode_mask(raw_mask):
    rows=[]
    for i in range(64**3):
        mask=(raw_mask[i//2]>>(4*(i%2)))&15
        if mask:
            rows.append([i//(64*64),(i//64)%64,i%64,mask])
    return ('\n'.join(','.join(map(str,row)) for row in rows)+'\n').encode()
def main():
    coarse=raw('depth15.csv.gz.b64')
    mask=raw('depth18.mask.gz.b64')
    assert sha(coarse)=='5dc112818779d75e1cc621935268b4bfbb06cb1b1fc062732b22a3302ef0e556'
    assert len(mask)==131072 and sha(mask)=='d2f628f519cf322f15a8e8cf2c4a3648d096b2b76d3d2e8b6eb4075886378717'
    expected=decode_mask(mask)
    assert sha(expected)=='82137a8f30212882bde11a23eadf1a5f97fa1ffb75809065cd710c582be53444'
    with tempfile.TemporaryDirectory() as td:
        td=Path(td)
        p15=td/'depth15.csv'
        p18=td/'depth18.csv'
        j15=td/'depth15.json'
        p15.write_bytes(coarse)
        run_compact(15,file=str(j15))
        assert canonical(json.loads(j15.read_text()))==coarse
        refine(p15,p18)
        assert p18.read_bytes()==expected
    subprocess.run([sys.executable,'-B',str(here/'jan02_mub_minimal_cone_replay.py'),'wide'],check=True)
    subprocess.run([sys.executable,'-B',str(here/'paircube_control.py')],check=True)
    subprocess.run([sys.executable,'-B',str(here/'effective_margin_audit.py')],check=True)
    print('PASS exact coarse and refined residuals, wide cone and algebra controls.')
if __name__=='__main__':main()
