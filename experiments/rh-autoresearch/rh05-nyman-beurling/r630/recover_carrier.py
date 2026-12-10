"""Reconstruct a finite Bernoulli grid without losing its decimal center.

The paired scalar Euclidean expression is algebraically identical to the
seven-jet evaluator. Arb enclosures include every arithmetic operation.
Infinite source and physical suppliers remain conditional.
"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import argparse, hashlib, json, sys, time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
FIXED='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads(p.read_text())
def st(v,n=650): return v.str(n,more=True)
def ab(q): q=Q(q); return arb(q.numerator)/q.denominator

def load(n,p):
 s=spec_from_file_location(n,p);m=module_from_spec(s);s.loader.exec_module(m);return m

class Paired:
 def __init__(self,A,S,N,a):
  scalar=load('scalar_reuse',ROOT/'r501/review/scalar_flatten.py')
  self.a=a;self.data=[]
  for i,(n,aa,b,m,C,D,En,Hn,L,Qn,Vn) in enumerate(scalar.levels(A,S,N)):
   E,H,V=arb(En)/S,arb(Hn)/S,arb(Vn)/S
   self.data.append((i,C,D,E,H,Qn,V,C*n+D*L,E*n+H*L))

 def value(self,t):
  out=arb(0);a=self.a
  for i,C,D,E,H,P,V,B,W in self.data:
   z=(-C*t).exp();den=-(-C*t).expm1();q=z/den
   le,lx=E*q,C*q;kee,kex=E*E*q/den,E*C*q/den
   if not i:
    ree=E**3*q*(1+2*q)/den;rex=E*E*C*q*(1+2*q)/den
    for j,(pp,vv) in enumerate(((P,V),(P+B,V+W))):
     l,x=vv+le,pp+lx
     f=(l*l+kee-l+arb(1)/6)*x+(2*l-1)*kex+rex
     f-=a*(l**3+3*l*kee+ree-arb(3)/2*(l*l+kee)+l/2)/3
     out+=(-1 if j else 1)*(-pp*t).exp()*f/den
   else:
    zz=(-D*t).exp();dd=-(-D*t).expm1();qq=zz/dd
    le+=H*qq;lx+=D*qq;kee+=H*H*qq/dd;kex+=H*D*qq/dd
    l,x=V+le-1,P+lx
    f=2*l*x+2*kex-a*(l*l+kee)
    diff=2*(W*x+l*B+W*B)-a*(2*l*W+W*W)
    zB=(-B*t).exp()
    term=(-P*t).exp()*(f*(-(-B*t).expm1())-zB*diff)/(den*dd)
    out+=(-1 if i%2 else 1)*term
  return out

def test():
 ctx.prec=1536
 flat=load('flat_test',ROOT/'r501/flattened_laplace.py')
 count=0
 for S in range(2,12):
  for A in range(1,S):
   for N in (2,7,25,39):
    aa=arb(-1)/3;e=Paired(A,S,N,aa)
    for tt in (arb(1)/10,arb(2),arb(7)):
     v=e.value(tt);want=arb(0)
     for n in range(1,N):
      u=ab(Q((n*A)%S,S));b2=u*u-u+arb(1)/6;b3=u**3-arb(3)/2*u*u+u/2
      want+=(-n*tt).exp()*(n*b2-aa*b3/3)
     assert v.overlaps(want) and abs(v-want)<arb('1e-400')
     count+=1
 inp=read(ROOT/'r519/input.json');A,S=int(inp['A']),int(inp['S']);aa=arb(int(inp['a_num']))/int(inp['a_den'])
 e=Paired(A,S,2**368+1,aa);f=flat.Evaluator(2**368+1,A,S)
 rows=[];start=time.perf_counter()
 for j in [-22804+1137*k for k in range(21)]:
  t=(arb(j)/90).exp();v=e.value(t)*t**3/2;want=flat.extract(f.flattened(t),aa)*t**3/2
  assert v.overlaps(want) and abs(v-want)<arb('1e-330');count+=1
  rows.append({'j':j,'paired':st(v,400),'jet':st(want,400)})
 result={'program_sha256':sha(Path(__file__)),'assertions':count,'native_crosscheck_seconds':time.perf_counter()-start,'rows':rows}
 (HERE/'evaluator_checks.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({k:v for k,v in result.items() if k!='rows'}),flush=True)

# Each block is an independent exact segment of the same original base grid.
# Resumption is bound to source, input and interval, not elapsed time.
def block(job):
 first,last=job;ctx.prec=1536
 inp=read(ROOT/'r519/input.json');assert sha(ROOT/'r519/input.json')==FIXED
 path=HERE/'blocks'/f'{first}_{last}.json'
 if path.exists():
  old=read(path)
  assert old['program_sha256']==sha(Path(__file__)) and old['input_sha256']==FIXED
  assert (old['first'],old['last'])==(first,last)
  return old
 A,S=int(inp['A']),int(inp['S']);a=arb(int(inp['a_num']))/int(inp['a_den'])
 e=Paired(A,S,2**368+1,a);total=arb(0);samples=[];start=time.perf_counter()
 for j in range(first,last+1):
  t=(arb(j)/90).exp();v=e.value(t)*t**3/180
  assert v.is_finite() and v.rad()<arb('1e-325'),(j,v.rad())
  total+=v
  if j in (first,last,(first+last)//2):samples.append({'j':j,'weighted_value':st(v,500)})
 assert total.rad()<arb('1e-322')
 out={'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,'first':first,'last':last,
      'nodes':last-first+1,'bits':1536,'K_bits':368,'h':'1/90',
      'sum':st(total),'arithmetic_radius':st(total.rad(),100),'samples':samples,
      'seconds':time.perf_counter()-start}
 assert arb(out['sum']).contains(total)
 path.write_text(json.dumps(out,indent=2)+'\n');return out

def base():
 start=time.perf_counter();(HERE/'blocks').mkdir(exist_ok=True)
 jobs=[(j,min(j+511,562)) for j in range(-22804,563,512)]
 results=[]
 with ProcessPoolExecutor(max_workers=3) as pool:
  for f in as_completed([pool.submit(block,j) for j in jobs]):
   r=f.result();results.append(r)
   print(json.dumps({'completed_blocks':len(results),'total_blocks':len(jobs),'nodes':sum(v['nodes'] for v in results),'seconds':round(time.perf_counter()-start,1)}),flush=True)
 ctx.prec=4096;results.sort(key=lambda r:r['first'])
 assert results[0]['first']==-22804 and results[-1]['last']==562
 assert all(b['first']==a['last']+1 for a,b in zip(results,results[1:]))
 acc=sum((arb(d['sum']) for d in results),arb(0));old=read(ROOT/'r519/review/source704.json')
 assert arb(old['finite_approx']).contains(acc) and acc.rad()<arb('1e-320')
 out={'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,'bits':1536,'K_bits':368,
      'h':'1/90','left':22804,'right':562,'nodes':23367,'blocks':len(results),
      'block_sha256':{f"blocks/{d['first']}_{d['last']}.json":sha(HERE/'blocks'/f"{d['first']}_{d['last']}.json") for d in results},
      'previous_source_sha256':sha(ROOT/'r519/review/source704.json'),
      'finite_approx':st(acc),'arithmetic_radius':st(acc.rad(),100),'seconds':time.perf_counter()-start,
      'previous_carrier_contains_fresh':True,'physical_realization_verified':False,'Lean_acceptance_claimed':False}
 (HERE/'precise_base.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k not in ('finite_approx','block_sha256')}),flush=True)

if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('mode',choices=['test','base']);args=parser.parse_args()
 {'test':test,'base':base}[args.mode]()
