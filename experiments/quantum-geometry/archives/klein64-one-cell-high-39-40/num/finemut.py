import subprocess, os, sys
from fractions import Fraction as F
# finemut.py MUT RECT ca cb nslices per_sec  （在一片上把 c 再切 nslices 份跑变异）
mut,R=sys.argv[1],sys.argv[2]; a,b=F(sys.argv[3]),F(sys.argv[4]); n=int(sys.argv[5]); per=sys.argv[6]
ov={'now2':dict(BIN='./src/cert15m',NOW2='1'),'khalf':{},'thm1':{},'g10':dict(GN='1025',GD='1024')}[mut]
ov.update(dict(kv.split('=') for kv in sys.argv[7:]))
h=(b-a)/n; res=[]
for i in range(n):
    lo,hi=a+i*h,a+(i+1)*h
    out=f'runs/mut/fine_{mut}_{R}_{lo.numerator}o{lo.denominator}_{hi.numerator}o{hi.denominator}.out'
    env=dict(os.environ,SPLITMODE='1',CEX='1',**ov)
    subprocess.run(['./runone.sh',R,str(lo.numerator),str(lo.denominator),str(hi.numerator),str(hi.denominator),per,out],env=env)
    t=open(out).read()
    st='PASS' if '-> PASS' in t else 'TIMEOUT' if '-> TIMEOUT' in t else 'FAIL'
    res.append(st+('*' if 'COUNTEREXAMPLE' in t else ''))
    open('runs/mut/summary.txt','a').write(f'fine {mut} {R} [{lo},{hi}] {st} cex={t.count("COUNTEREXAMPLE")}\n')
print(mut,R,a,b,res,flush=True)
