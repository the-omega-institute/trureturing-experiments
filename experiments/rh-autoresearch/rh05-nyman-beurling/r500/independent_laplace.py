"""Round 500 rational Bernoulli-source experiment.

Requires Python >=3.12 and python-flint==0.8.0.
All input and output locations are explicit command-line arguments.
"""
import sys,json,time,math
from fractions import Fraction
from pathlib import Path
from flint import arb,ctx
sys.set_int_max_str_digits(40000)
ctx.prec=1536
input_file=Path(sys.argv[1]).resolve()
output_file=Path(sys.argv[2]).resolve()
d=json.loads(input_file.read_text())
A,S=int(d['A']),int(d['S']); aa=arb(int(d['a_num']))/arb(int(d['a_den']))
p=int(sys.argv[3]) if len(sys.argv)>3 else 128;cut=2**(p+8);n,a,b,m,C,D,Es,Fs=cut+1,A,0,S,1,0,A,-S
levels=[]
while True:
    M=(a*(n-1)+b)//m if a else 0
    levels.append((n,a,b,m,C,D,Es,Fs,M))
    if not a or not M:break
    qa,an=divmod(m,a);qb,bn=divmod(m+a-1-b,a)
    n,a,b,m,C,D,Es,Fs=M,an,bn,a,D+qa*C,C,Fs+qa*Es,Es
# one mixed n derivative and up to three residue derivatives, total degree <=3
ix=[(0,0),(1,0),(0,1),(2,0),(1,1),(3,0),(2,1)];di={x:i for i,x in enumerate(ix)}
pairs=[];proper=[]
for i,j in ix:
    pairs.append([(di[(r,s)],di[(i-r,j-s)]) for r in range(i+1) for s in range(j+1) if (r,s) in di and (i-r,j-s) in di])
    proper.append([(k,l) for k,l in pairs[-1] if k])
ONE=[arb(1)]+[arb(0) for _ in range(6)]
Z=[arb(0) for _ in range(7)]
def add(a,b):return [x+y for x,y in zip(a,b)]
def sub(a,b):return [x-y for x,y in zip(a,b)]
def mul(a,b):return [sum((a[k]*b[l] for k,l in q),arb(0)) for q in pairs]
def inv(a):
    q=[1/a[0]]
    for ps in proper[1:]:q.append(-q[0]*sum((a[k]*q[l] for k,l in ps),arb(0)))
    return q
sarb=arb(S)
# exact epsilon slopes are integer multiples of 1/S; no interval floor is taken.
le=[(n,a,b,m,C,D,arb(Es)/sarb,arb(Fs)/sarb,M) for n,a,b,m,C,D,Es,Fs,M in levels]
qbs=[(levels[i][3]+levels[i][1]-1-levels[i][2])//levels[i][1] if i<len(levels)-1 else 0 for i in range(len(levels))]
def ex(t,c,e):
    z=(-t*c).exp();e2=e*e;zc=z*c
    return [z,z*e,zc,z*e2/2,zc*e,z*e2*e/6,zc*e2/2]
def eval_g(t):
    child=None
    for i in range(len(le)-1,-1,-1):
        n,a,b,m,C,D,E,F,M=le[i]
        u=ex(t,C,E)
        num=sub(ONE,ex(t,C*n+D*M,E*n+F*M))
        if child is not None:
            v=ex(t,D,F)
            factor=mul(sub(v,ONE),ex(t,qbs[i]*C,qbs[i]*E))
            num=add(num,mul(factor,child))
        child=mul(num,inv(sub(ONE,u)))
    g2=2*child[6]-child[4]+child[2]/6
    g3=6*child[5]-3*child[3]+child[1]/2
    return g2-aa*g3/3
h=arb(8)/(p+16)
ln2=arb(2).log()
left_float=(p+8)*math.log(2)/float(h)
LM=math.ceil(left_float)
assert arb(LM)*h>=(p+8)*ln2 and arb(LM-1)*h<(p+8)*ln2
# Use the stronger right-tail target, valid beyond the small benchmark range.
Ttarget=(p+16)*ln2+2*arb(p+16).log()
RN=math.ceil(float(Ttarget.log()/h))
assert arb(RN)*h>=Ttarget.log() and arb(RN-1)*h<Ttarget.log()
start=time.perf_counter();acc=arb(0)
for j in range(-LM,RN+1):
    t=(j*h).exp();acc+=t*t*t*eval_g(t)/2
approx=h*acc
T=(RN*h).exp()
e_dis=arb(5)/((2*arb.pi()**2/(3*h)).exp()-1)
e_left=(-LM*h).exp()/12
e_right=(-T).exp()*(T*T+2*T+2)/(12*(1-(-T).exp())**2)
e_source=arb(1)/(6*cut)
err=e_dis+e_left+e_right+e_source
out={'p':p,'precision_bits':ctx.prec,'levels':len(levels),'nodes':LM+RN+1,'left':LM,'right':RN,'seconds':time.perf_counter()-start,'J_approx':approx.str(70),'arithmetic_radius':approx.rad().str(10),'analytic_radius':err.str(20),'normalized_radii':{'disc':(e_dis*2**p).str(10),'left':(e_left*2**p).str(10),'right':(e_right*2**p).str(10),'source':(e_source*2**p).str(10)}}
assert approx.rad()<arb(2)**(-p-16)
assert err<arb(2)**(-p-8)
output_file.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out))
