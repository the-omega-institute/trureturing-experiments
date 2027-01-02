import sys,json,pathlib
import compressed_affine as ca
import projection_affine_optimized as pa
root=pathlib.Path(__file__).resolve().parent
d=json.load(open(root/'candidate_coeffs12.json'))
K=[tuple(tuple(z) for z in w) for w in d['keys']]
ca.keys={w:i for i,w in enumerate(K)}
C=list(map(int,d['nums']));den=int(d['den'])
assert len(K)==len(ca.keys)==len(C)==8250 and K[0]==() and C[0]==den>0
count=0
for m in [1,2,3]:
 n=0
 for v in pa.contexts(12-m-2,m):
  r=pa.srcrow(v,m)
  assert len(ca.keys)==8250 and sum(c*C[j] for j,c in r.items())==0,(m,v)
  n+=1
 assert n==[28979,12395,1659][m-1]
 count+=n
 print('PASS original centered trace context cohort',m,n,flush=True)
assert count==43033
print('PASS normalization and complete original trace source rows',count,flush=True)
