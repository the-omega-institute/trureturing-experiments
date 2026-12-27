import ast,re,sys,itertools,collections,math
s=open(sys.argv[1]).read()
p=ast.literal_eval(re.search(r'def p : Array \(Array Nat\) := (.*)',s).group(1).replace('#',''))
rows=ast.literal_eval(re.search(r'def orbitRows : List \(Nat × Nat × List Nat\) := (.*)',s).group(1))
pairs=list(itertools.combinations(range(4),2))
assert len(p)==4 and all(sorted(x)==list(range(80)) for x in p)
tbl=[[None]*6 for _ in range(160)]
for i,(a,b,ts) in enumerate(rows):
    k=pairs.index((a,b))
    for t in ts:
        u=80+p[a][t]
        assert tbl[t][k] is None and tbl[u][k] is None
        tbl[t][k]=tbl[u][k]=i
assert len(rows)==25 and all(None not in x and len(set(x))==6 for x in tbl)
def idx(a,b):return pairs.index(tuple(sorted((a,b))))
frames=collections.Counter()
for t in tbl:
    for k,(a,b) in enumerate(pairs):
        c,d=[x for x in range(4) if x not in (a,b)]
        frames[(t[5-k],t[5-idx(a,c)],t[5-idx(a,d)],t[5-idx(c,d)],t[5-idx(b,d)],t[5-idx(b,c)])]+=1
assert sum(frames.values())==960
for t in tbl:
    for k in range(3):
        assert (t[k],t[5-k]) in [(i,op) for i,j,l,op,v,w in frames] or (t[5-k],t[k]) in [(i,op) for i,j,l,op,v,w in frames]
B=[2932084,1001656,1002421,1394505,1448979,1393805,3344779,1002717,1198686,2835352,1194444,1417278,1008434,1330777,1008056,1024302,1108584,1127182,1010740,1097702,3062879,1009562,1430666,2884000,1007115]
D=10**6; H=10**5; Q=math.factorial(14)*H**14
def T(h):
    return sum((-1)**k*(math.factorial(14)//math.factorial(2*k))*h**(2*k)*H**(14-2*k) for k in range(8))
sums=[0]*25; maxP=0; minh=10**9; maxh=0; checks=0; corners=0
for (i,j,k,op,l,m),wt in frames.items():
    r=B[i]
    maxP=max(maxP,(r-D)*(B[op]-D))
    assert (r-D)*(B[op]-D)<4*D*D
    C=[]
    for bits in range(16):
        y,z,v,w=[B[n] if bits>>a&1 else D for a,n in enumerate((j,k,l,m))]
        N=D*(y*z+v*w)+r*(y*v+z*w)-D*(r*r-D*D)
        R=2*r*y*w+D*(r*r+y*y+w*w-D*D)
        S=2*r*z*v+D*(r*r+z*z+v*v-D*D)
        assert R>0 and S>0
        C.append((N,R*S));corners+=1
    def check(h):
        global checks
        p=T(h)
        for N,RS in C:
            checks+=1
            valid=(N<=0 or N*N*Q*Q<RS*p*p) if p>0 else N<0 if p==0 else N<0 and N*N*Q*Q>RS*p*p
            if not valid:return False
        return True
    lo,hi=0,314160
    while hi-lo>1:
        h=(hi+lo)//2
        if check(h):lo=h
        else:hi=h
    assert check(lo) and lo>0
    sums[i]+=wt*lo;minh=min(minh,lo);maxh=max(maxh,lo)
assert sums==[824997,824819,824906,824998,824998,824996,824997,824932,824996,824995,824992,824995,824972,824996,824988,824986,824990,824990,824977,824997,824997,824966,824995,824996,824959]
assert maxP==3985655509836;assert len(frames)==318 and corners==5088
print('owner sums:',sums,'max opposition:',maxP,'corner patterns:',corners,'signed comparisons:',checks,'floor range:',(minh,maxh))

