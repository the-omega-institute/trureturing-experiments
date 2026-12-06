"""Bound discrimination of depths one and two for real, reference-free signal inputs."""
from itertools import product
from fractions import Fraction as F
from pathlib import Path
import runpy,sys
from flint import fmpq,fmpq_mat
ref=runpy.run_path(str(Path(__file__).with_name('real-query-moments.py')),run_name='__main__')
counts=ref['counts'];rot=ref['rot'];matrices=ref['matrices']
pairs=list(product(range(3),repeat=2))
def Q(x):return fmpq(x.numerator,x.denominator)
rots={p:rot(p) for p in ref['labels']}
S=fmpq_mat([[Q(sum(counts[s,t]*rots[s][i][k]*rots[t][j][l] for s,t in counts)/F(10000)) for k,l in pairs] for i,j in pairs])
D=S-S*S
gram=D.transpose()*D
def positive(matrix):
    for i in range(1,matrix.nrows()+1):
        if fmpq_mat([[matrix[j,k] for k in range(i)] for j in range(i)]).det()<=0:return False
    return True
lo,hi=0,1000000
while hi-lo>1:
    m=(lo+hi)//2
    if positive(fmpq_mat([[fmpq(m*m,10**12)*(i==j)-gram[i,j] for j in range(9)] for i in range(9)])):hi=m
    else:lo=m
print('operator norm bracket, millionths',lo,hi)
rays=[q for q in product((-1,0,1),repeat=4) if any(q) and next(t for t in q if t)>0]
def coord(ray):
    q=ray;n=sum(x*x for x in q)
    return fmpq_mat([[fmpq(sum(q[i]*q[j]*m[4*i+j] for i,j in product(range(4), repeat=2)),n)] for m in matrices])
best=(fmpq(0),(),())
for q in rays:
    col=D*coord(q)
    for r in rays:
        v=abs((coord(r).transpose()*col)[0,0])/8
        if v>best[0]:best=(v,q,r)
print('rational witness advantage',best)
