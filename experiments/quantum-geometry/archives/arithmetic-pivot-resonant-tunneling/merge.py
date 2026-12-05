from pathlib import Path
import json
import sys

from flint import arb,ctx
from quadrature import jobs, tail

root=Path(__file__).parent
block=sys.argv[1]
ctx.prec=416
candidates={}
tested=0
for name in (f"integrals-{block}.jsonl",f"grouped-{block}.jsonl",f"rapid-{block}.jsonl",f"rapid-real-{block}.jsonl",f"taylor-real-{block}.jsonl",f"wide-real-{block}.jsonl",f"taylor-window-{block}.jsonl"):
    path=root/name
    if not path.exists():
        continue
    for line in path.read_text().splitlines():
        row=json.loads(line)
        row['engine']=name
        job=tuple(row['job'])
        prec,family,sig,T,mode,*_=job
        ctx.prec=prec
        bound=tail(arb(sig),T,row['L'],mode=='-',family=='mock')
        assert bound.is_finite()
        row['tail']=bound.str(ctx.dps+8,more=True)
        ball=arb(row['finite'])+arb(0,bound.upper())
        row['full']=ball.str(ctx.dps+8,more=True)
        ctx.prec=416
        if job in candidates:
            old=arb(candidates[job]['full'])
            assert ball.overlaps(old),(job,ball,old)
            tested+=1
            if ball.rad() >= old.rad():
                continue
        candidates[job]=row
missing=set(jobs(block,[256,320]))-candidates.keys()
print(block,len(candidates),'raw results',tested,'duplicate overlaps',len(missing),'pending')
(root/f'certified-integrals-{block}.jsonl').write_text(''.join(
    json.dumps(candidates[t])+'\n' for t in sorted(candidates)))
if missing:
    print(sorted({m[:5] for m in missing}))
