from fractions import Fraction as F
from itertools import accumulate
def parts(n,k,m=None):
    if k==0:
        if n==0: yield ()
        return
    m=n if m is None else min(m,n)
    for a in range(min(m,n-k+1),max(1,(n+k-1)//k)-1,-1):
        for tail in parts(n-a,k-1,a):
            yield (a,)+tail
counts={'admissible':0,'square':0,'tight_last':0,'strict_tail':0,'positive_earlier_cut':0}
for total in range(2,15):
    for M in range(1,total+1):
        for lam in parts(total,M):
            L=list(accumulate(lam))
            for N in range(M,total+1):
                for p in parts(total,N):
                    P=list(accumulate(p))
                    if any(P[j]>L[j] for j in range(M)):continue
                    counts['admissible']+=1
                    if N==M:
                        counts['square']+=1
                        continue
                    if M==1 or P[M-2]==L[M-2]:
                        counts['tight_last']+=1
                        assert sum(p[M-1:])==lam[-1]
                        assert N-M+1>=2
                    else:
                        counts['strict_tail']+=1
                        k=max((j+1 for j in range(M-1)if P[j]==L[j]),default=0)
                        assert k<=M-2
                        if k:counts['positive_earlier_cut']+=1
                        assert sum(p[:k])==sum(lam[:k])
                        assert sum(p[k:])==sum(lam[k:])
                        assert all(sum(p[k:k+j])<sum(lam[k:k+j])for j in range(1,M-k+1))
# Exact weighted projector examples, all rational coordinates.
def verify(lam,p,vs,n_distinct):
    d=len(lam)
    assert all(sum(x*x for x in v)==1 for v in vs)
    proj=[tuple(v[i]*v[j]for i in range(d)for j in range(d))for v in vs]
    assert len(set(proj))==n_distinct
    assert all(sum(p[k]*proj[k][d*i+j]for k in range(len(p)))==(lam[i]if i==j else 0)for i in range(d)for j in range(d))
e1=(F(1),F(0),F(0));e2=(F(0),F(1),F(0));e3=(F(0),F(0),F(1))
verify((F(1,2),F(1,4),F(1,4)),(F(1,2),)+(F(1,8),)*4,
       (e1,e2,e3,(F(0),F(3,5),F(4,5)),(F(0),F(-4,5),F(3,5))),5)
verify((F(1,3),)*3,(F(1,3),F(1,3),F(1,6),F(1,6)),(e1,e2,e3,e3),3)
verify((F(1,2),F(1,3),F(1,6)),(F(1,2),F(1,3),F(1,6)),(e1,e2,e3),3)
verify((F(1),),(F(1,2),F(1,2)),((F(1),),(F(1),)),1)
print(counts,'four exact rational projector controls PASS')
