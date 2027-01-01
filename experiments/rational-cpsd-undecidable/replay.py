from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations
# Directed labelled edges. e=(key,source,target); canonical key (smaller vertex,larger vertex,label).
def rev(e):return e[0],e[2],e[1]
def chart(k,rels,w):
    if k==0:k=1;rels=[(1,)];w=()
    if not w:w=(1,-1)
    edges={};faces=[];cycles=[];nxt=2+2*k
    def edge(i,j,label=None):
        assert i!=j
        key=(min(i,j),max(i,j),label);edges.setdefault(key,(key,key[0],key[1]));return key,i,j
    def face(e,f,g):
        assert e[2]==f[1] and f[2]==g[1] and g[2]==e[1]
        assert len({e[1],f[1],g[1]})==3
        faces.append((e,f,g))
    loops=[]
    for i in range(k):
        a=2+2*i;b=a+1;loops.append([edge(0,a),edge(a,b),edge(b,0)])
    H0=edge(0,1,'zero');Hw=edge(0,1,'word')
    def path(word):
        # Reverse traversal guarantees actual composition is conventional word evaluation.
        return [e for x in word[::-1] for e in (loops[x-1] if x>0 else [rev(e) for e in loops[-x-1][::-1]])]
    for bottom in [path(r) for r in rels if r]+[path(w)+[H0,rev(Hw)]]:
        L=len(bottom);assert L>=3
        t=list(range(nxt,nxt+L));c=nxt+L;nxt+=L+1;new=[]
        for j,e in enumerate(bottom):
            _,i,l=e;a=t[j];b=t[(j+1)%L]
            v0=edge(i,a);v1=edge(l,b);d=edge(i,b);top=edge(a,b);j0=edge(c,a);j1=edge(c,b)
            face(e,v1,rev(d));face(v0,top,rev(d));face(j0,top,rev(j1))
            new.append((e,v0,v1,d,top,j0,j1))
        cycles.append(new)
    assert len({tuple(sorted(e[1] for e in f)) for f in faces})==len(faces)
    return nxt,edges,faces,loops,H0,Hw,cycles,w

def layouts(chart):
    n,edges,faces,loops,H0,Hw,cycles,w=chart
    # coordinates for abstract Gram: diagonal vertex i, offdiag labelled edge key.
    # offdiag coordinate weight 2 exactly accounts for its transpose.
    lab=[{i:F(1)} for i in range(n)];ec={};tc=[];cert=[]
    for key,e in edges.items():
        i,j,_=key
        for sign in [1,-1]:
            q={i:F(1,5),j:F(4,5),key:F(2*sign,5)}
            r={i:F(4,5),j:F(1,5),key:F(-2*sign,5)}
            z=len(lab);lab.extend([q,r]);ec[key,sign]=z;cert.append({z:1,z+1:1,i:-1,j:-1})
        cert.append({ec[key,1]:1,ec[key,-1]:1,i:-F(2,5),j:-F(8,5)})
    for T in faces:
        vs=[e[1] for e in T];q={i:F(1,3) for i in vs};r={i:F(2,3) for i in vs}
        for key,_,_ in T:q[key]=F(1,3);r[key]=F(-1,3)
        z=len(lab);lab.extend([q,r]);tc.append(z)
        cert.append({z:1,z+1:1,**{i:-1 for i in vs}})
        c={z:1,**{i:-F(1,3) for i in vs}}
        for key,_,_ in T:c[ec[key,1]]=-F(5,12);c[ec[key,-1]]=F(5,12)
        cert.append(c)
    def gram(a,b):return sum(v*b.get(k,0)*(1 if isinstance(k,int) else 2) for k,v in a.items())
    G={}
    for i,j in combinations_with_replacement(range(len(lab)),2):
        v=gram(lab[i],lab[j]);assert 0<=v<=2 and (225*v).denominator==1
        if v:G[i,j]=v
    def gv(i,j):return G.get((min(i,j),max(i,j)),F(0))
    for c in cert:assert sum(a*b*gv(i,j) for i,a in c.items() for j,b in c.items())==0
    for z in [*ec.values(),*tc]:assert gv(z,z+1)==0
    for i,j in combinations_with_replacement(range(n),2):assert gv(i,j)==(i==j)
    c={ec[H0[0],1]:F(1,2),ec[H0[0],-1]:F(-1,2),ec[Hw[0],1]:F(-1,2),ec[Hw[0],-1]:F(1,2)}
    assert sum(a*b*gv(i,j) for i,a in c.items() for j,b in c.items())==F(16,25)
    return lab,G,cert,ec,tc

# finite quotient regular permutation witnesses. Representation maps generated finite group
# elements via left multiplication. Permutation p maps x->p[x].
def compose(p,q):return tuple(p[x] for x in q)
def inverse(p):return tuple(p.index(i) for i in range(len(p)))
def finite_group(gens):
    I=tuple(range(len(gens[0])));E=[I];seen={I}
    for p in E:
        for q in gens:
            r=compose(p,q)
            if r not in seen:seen.add(r);E.append(r)
    ind={p:i for i,p in enumerate(E)}
    return [tuple(ind[compose(g,p)] for p in E) for g in gens]

def actual(chart,layouts,gens):
    n,edges,faces,loops,H0,Hw,cycles,w=chart;lab,G,cert,ec,tc=layouts
    gens=finite_group(gens);d=len(gens[0]);I=tuple(range(d));trans={}
    def put(e,p):
        key,i,j=e;q=p if i<j else inverse(p)
        if key in trans:assert trans[key]==q
        else:trans[key]=q
    def get(e):
        key,i,j=e;q=trans[key];return q if i<j else inverse(q)
    for loop,p in zip(loops,gens):put(loop[0],I);put(loop[1],p);put(loop[2],I)
    word=I
    for x in w:word=compose(word,gens[x-1] if x>0 else inverse(gens[-x-1]))
    assert word!=I and all(word[i]!=i for i in range(d))
    put(H0,I);put(Hw,word)
    for cy in cycles:
        prefix=I
        for e,v0,v1,di,top,j0,j1 in cy:
            q=get(e);put(v0,I);put(v1,I);put(di,q);put(top,q);put(j0,prefix);prefix=compose(q,prefix);put(j1,prefix)
        assert prefix==I
    assert set(trans)==set(edges)
    for e,f,g in faces:assert compose(get(g),compose(get(f),get(e)))==I
    # build actual unscaled sparse real rational projectors with d-dimensional fibers,
    # then exact Gram tr(Q_i Q_j)/d (d copies each scaled 1/d equals that Gram).
    Q=[]
    for a in lab:
        b={}
        for k,v in a.items():
            if isinstance(k,int):
                for j in range(d):b[k*d+j,k*d+j]=v
            else:
                i,j,_=k;p=trans[k]
                for x in range(d):b[j*d+p[x],i*d+x]=v;b[i*d+x,j*d+p[x]]=v
        Q.append(b)
    # literal idempotence by sparse multiplication
    for b in Q:
        c={};rows={}
        for (i,j),a in b.items():rows.setdefault(i,[]).append((j,a))
        for (i,k),a in b.items():
            for j,v in rows.get(k,[]):c[i,j]=c.get((i,j),0)+a*v
        assert {k:v for k,v in c.items() if v}==b
    for i,j in combinations_with_replacement(range(len(Q)),2):
        tr=sum((a*Q[j].get((v,u),0) for (u,v),a in Q[i].items()),F(0))/d
        assert tr==G.get((i,j),0)
    return d,len(Q),len(Q)*(len(Q)+1)//2

cases=[
 ('C2',1,[(1,1)],(1,),[(1,0)]),
 ('C3',1,[(1,1,1)],(-1,),[(1,2,0)]),
 ('V4',2,[(1,1),(2,2),(1,2,-1,-2)],(1,2),[(1,0,2,3),(0,1,3,2)]),
 ('S3',2,[(1,1),(2,2,2),(1,2,1,2)],(1,2,-1,-2),[(1,0,2),(1,2,0)]),
 ('trivial length-one',1,[(),(1,)],(1,),None),
 ('C2 dead word',1,[(1,1)],(1,1),None),
 ('syntactic empty word',1,[(1,1)],(),None),
 ('zero generator',0,[],(),None),
]
for name,k,rels,w,gens in cases:
    ch=chart(k,rels,w);la=layouts(ch);n,e,f,*_=ch;lab,G,cert,ec,tc=la
    print(name,'vertices/edges/faces/labels/nnz/Gram identities',n,len(e),len(f),len(lab),len(G),len(cert), 'literal positive replay' if gens else 'abstract no-case')
    if gens:print('regular quotient order/labels/full upper Gram:',actual(ch,la,gens))
