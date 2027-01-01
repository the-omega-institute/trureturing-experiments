from itertools import combinations
import sympy as S
# Literal primary Afonin-Hildebrand-Dickinson Table 1 (in the printed order).
supports={
1:"12 13 14 25 36 456",
2:"12 13 14 25 356 456",
3:"12 13 14 256 356 456",
4:"12 13 24 345 156 456",
5:"12 13 145 246 346 456",
6:"12 13 245 345 246 356",
7:"15 26 123 234 345 456",
8:"12 134 135 246 346 256",
9:"12 134 135 246 346 456",
10:"12 134 135 246 356 456",
11:"123 124 125 136 246 346",
12:"123 124 125 136 246 356",
13:"123 234 345 456 156 126",
14:"12 13 14 25 45 36 56",
15:"12 134 135 146 256 356 456",
16:"123 124 125 136 246 346 356",
17:"123 124 125 136 246 356 456",
18:"123 234 345 145 125 346 146 126",
19:"345 145 125 123 156 2346"}
supp={k:v.split() for k,v in supports.items()}
assert set(supp)==set(range(1,20))
# Distinct support antichains; all six-ray cases 1..13 and 19, else 7 or 8.
for k,v in supp.items():
    assert len(set(v))==len(v)
    assert all(not(set(x)<=set(y) or set(y)<=set(x)) for x,y in combinations(v,2))
    assert (len(v)==6)==(k<=13 or k==19)
for k in range(1,7):
    assert '12' in supp[k] and '13' in supp[k]
# Literal primary Table 4 prescribed action zeros, (ray ordinal,row).
action={
'7':[(1,4),(1,2),(2,3),(2,1)],
'8':[(1,3),(1,6),(2,5)],
'9.1':[(1,3),(6,2),(1,6)],
'9.2':[(1,3),(1,5),(1,6)],
'10':[(1,3),(4,5),(1,6)],
'11':[(1,5),(2,5),(6,5)],
'12':[(6,4),(2,5)],
'13.1':[(1,4),(2,5),(3,6)],
'13.2':[(1,4),(5,2),(3,6)],
'19':[(2,6),(5,4)]}
# For selected (u,v), support v is contained in support u plus source-forced zero rows.
# Case10 source Table1 has 356 before456, so selected pair references ordinal 6.
witness={
'7':(2,3),'8':(2,3),'9.1':(6,4),'9.2':(1,3),
'10':(4,6),'11':(1,3),'12':(2,3),'13.1':(1,2),'13.2':(1,2),'19':(2,5)}
for case,(i,j) in witness.items():
    v=supp[int(case.split('.')[0])]
    zeros=set(v[i-1])|{str(r) for h,r in action[case] if h==i}
    assert set(v[j-1])<=zeros and i!=j
    print(case,v[i-1],v[j-1],''.join(sorted(zeros)))
# Abstract rank mechanism: congruence by any invertible basis is an isomorphism.
# On standard basis, any two-ray compatibility produces an exclusive offdiagonal.
def symvec(M):
    return S.Matrix([M[i,j] for i in range(M.rows) for j in range(i,M.cols)])
def rank_outers(vs):
    return S.Matrix.hstack(*(symvec(v*v.T) for v in vs)).rank()
I=S.eye(6); V=[I[:,i] for i in range(6)]
for i,j in combinations(range(6),2):
    assert rank_outers(V+[V[i]+V[j]])==7
# Extra ray coordinates need not nonnegative in basis; all support size>=2 gives an extra independent outer.
patterns=0
for mask in range(1,64):
    if mask.bit_count()<2:continue
    v=S.Matrix([(-1)**i*(i+1) if (mask>>i)&1 else 0 for i in range(6)])
    assert rank_outers(V+[v])==7
    patterns+=1
# Padded exceptional order5 basis plus e6, all five mixed rays give 11.
assert rank_outers(V+[V[i]+V[5] for i in range(5)])==11
# Nonnegative extreme offdiag Eij leaves all six diagonal rays and all other mixed pairs.
for i,j in combinations(range(6),2):
    assert rank_outers(V+[V[u]+V[v] for u,v in combinations(range(6),2) if (u,v)!=(i,j)])==20
# Diagonal Eii leaves five-dimensional full Sym5 span.
for i in range(6):
    W=[V[j] for j in range(6) if j!=i]
    assert rank_outers(W+[W[u]+W[v] for u,v in combinations(range(5),2)])==15
assert (6**2-5*6+8)//2==7
print("PASS 19 actual support cases, 10 action-zero subcharts, 15 compatible basis pairs,",patterns,"extra-ray coordinate patterns, padded rank11 and nonexceptional ranks15/20")
