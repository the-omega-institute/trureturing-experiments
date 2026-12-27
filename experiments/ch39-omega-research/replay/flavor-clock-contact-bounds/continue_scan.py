"""Resume two independent, single-threaded sides from a contiguous checkpoint."""
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from functools import cache
from pathlib import Path
import json
import sys
import scan_contact

@cache
def model():
    return scan_contact.model()

def block(start,count):
    m=model()
    physical=m['physical']
    old=physical['observables']
    hits={}
    arb=scan_contact.arb
    def collect(n):
        vals=old(n)
        if physical['inside'](vals[1],arb('.117'),arb('.119')) and physical['inside'](vals[2],arb('.998'),arb('1.002')):
            hits[n]=[vals[1].str(18),vals[2].str(18)]
        return vals
    try:
        physical['observables']=collect
        result=m['check_gap_block']((start,count))
        assert result[0]==count and result[-1]==len(hits)
        return [start,count,*result],hits
    finally:
        physical['observables']=old

def main(center):
    file=Path(f'scan-{center}.json')
    data=json.loads(file.read_text())
    counts=sorted(data['counts'])
    assert all(a[0]+a[1]==b[0] for a,b in zip(counts,counts[1:]))
    assert counts[0][0]<=center<counts[-1][0]+counts[-1][1]
    bounds={-1:counts[0][0],1:counts[-1][0]+counts[-1][1]}
    stride=1024
    def next_run(direction,executor,pending):
        hits=list(map(int,data['hits']))
        if any((n>center if direction==1 else n<=center) for n in hits):
            return
        start=bounds[direction]-(stride if direction==-1 else 0)
        bounds[direction]+=direction*stride
        pending[executor.submit(block,start,stride)]=direction
    pending={}
    with ProcessPoolExecutor(max_workers=2) as ex:
        for direction in (-1,1): next_run(direction,ex,pending)
        while pending:
            done,_=wait(pending,return_when=FIRST_COMPLETED)
            for job in done:
                direction=pending.pop(job)
                record,hits=job.result()
                data['counts'].append(record)
                data['hits'].update({str(k):v for k,v in hits.items()})
                tmp=file.with_suffix('.partial')
                tmp.write_text(json.dumps(data,indent=2))
                tmp.replace(file)
                print(record,sorted(map(int,data['hits'])),flush=True)
                next_run(direction,ex,pending)
    ids=list(map(int,data['hits']))
    print('adjacent accepted nodes',max(n for n in ids if n<=center),min(n for n in ids if n>center),flush=True)

if __name__=='__main__': main(int(sys.argv[1]))
