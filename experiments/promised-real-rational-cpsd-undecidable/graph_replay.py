from fractions import Fraction as F
from itertools import combinations_with_replacement
# chart; generator 1 = J, last generator k+1 = U; special gauge path is NEVER a direct parallel identity edge.
def reverse(e):return e[0],e[2],e[1]
def chart(k,rels):
    U=k+1;J=1;nxt=3+2*U;edges={};faces=[];cycles=[]
    def edge(i,j,label=None):
        assert i!=j
        key=(min(i,j),max(i,j),label);edges.setdefault(key,(key,key[0],key[1]));return key,i,j
    def face(e,f,g):
        assert e[2]==f[1] and f[2]==g[1] and g[2]==e[1] and len({e[1],f[1],g[1]})==3
        faces.append((e,f,g))
    loops=[]
    for i in range(U):
        a=3+2*i;b=a+1;loops.append([edge(0,a),edge(a,b),edge(b,0)])
    gauge=[edge(0,2),edge(2,1)]
    special={a:edge(0,1,a) for a in [0,1,-1,6,-6]}
    words={0:(J,),1:(U,),-1:(-U,),6:(U,)*6,-6:(-U,)*6}
    def path(word):return [e for x in word[::-1] for e in (loops[x-1] if x>0 else [reverse(e) for e in loops[-x-1][::-1]])]
    bs=[path(r) for r in [*rels,(J,J), (U,J,-U,-J)] if r]+[path(words[a])+gauge+[reverse(special[a])] for a in words]
    # all real bypass trivial G relators hold including duplicates
    for bottom in bs:
        L=len(bottom);assert L>=3;t=list(range(nxt,nxt+L));c=nxt+L;nxt+=L+1;new=[]
        for j,e in enumerate(bottom):
            _,i,l=e;a=t[j];b=t[(j+1)%L];v0=edge(i,a);v1=edge(l,b);d=edge(i,b);top=edge(a,b);j0=edge(c,a);j1=edge(c,b)
            face(e,v1,reverse(d));face(v0,top,reverse(d));face(j0,top,reverse(j1));new.append((e,v0,v1,d,top,j0,j1))
        cycles.append(new)
    assert len({tuple(sorted(e[1] for e in f)) for f in faces})==len(faces)
    assert {e for e in edges if e[:2]==(0,1)}=={v[0] for v in special.values()}
    return nxt,edges,faces,loops,gauge,special,cycles
# signed permutations tuple ±(index+1), composition target on left
def compose(p,q):return tuple((1 if t>0 else -1)*p[abs(t)-1] for t in q)
def inv(p):
    q=[0]*len(p)
    for i,t in enumerate(p):q[abs(t)-1]=(1 if t>0 else -1)*(i+1)
    return tuple(q)
def mult(x,y):return x[0]+y[0],compose(x[1],y[1])
def rinv(x):return -x[0],inv(x[1])
def trp(p):return sum((1 if t>0 else -1) for i,t in enumerate(p) if abs(t)==i+1)
Pmom={0:F(1),1:F(-1,114),2:F(-123,380),5:F(53,285),6:F(167,570),7:F(997,2850),12:F(-1879,4750)}
Qmom={d:(-v if d in [1,6] else v) for d,v in Pmom.items()}
# matrix entries: (transport,coefficient). Multiplication is actual isometric transport monomial multiplication.
def plus(A,B,s=1):
    C=A.copy()
    for ij,(h,v) in B.items():
        if ij in C:
            k,a=C[ij];assert k==h;a+=s*v
            if a:C[ij]=(h,a)
            else:del C[ij]
        elif v:C[ij]=(h,s*v)
    return C
def times(A,B):
    C={};by={}
    for (i,j),v in B.items():by.setdefault(i,[]).append((j,v))
    for (i,k),(h,a) in A.items():
        for j,(g,b) in by.get(k,[]):C=plus(C,{(i,j):(mult(h,g),a*b)})
    return C

def branch(ch,gens,mode):
    n,edges,faces,loops,gauge,special,cycles=ch;d=len(gens[0]);I=tuple(range(1,d+1));one=(0,I);trans={};U=(1,I)
    assert len(gens)==len(loops)-1
    def put(e,p):
        key,i,j=e;q=p if i<j else rinv(p)
        if key in trans:assert trans[key]==q
        else:trans[key]=q
    def get(e):key,i,j=e;q=trans[key];return q if i<j else rinv(q)
    for loop,p in zip(loops,[(0,g) for g in gens]+[U]):put(loop[0],one);put(loop[1],p);put(loop[2],one)
    for e in gauge:put(e,one)
    for a,e in special.items():put(e,(0,gens[0]) if a==0 else (a,I))
    for cy in cycles:
        pref=one
        for e,v0,v1,di,top,j0,j1 in cy:
            h=get(e);put(v0,one);put(v1,one);put(di,h);put(top,h);put(j0,pref);pref=mult(h,pref);put(j1,pref)
        assert pref==one
    assert set(trans)==set(edges)
    for e,f,g in faces:assert mult(get(g),mult(get(f),get(e)))==one
    def diag(vs):return {(i,i):(one,F(1)) for i in vs}
    lab=[diag([i]) for i in range(n)];ec={};tc=[];cert=[]
    for key in edges:
        i,j,_=key;h=trans[key]
        for sg in [1,-1]:
            Q={(i,i):(one,F(1,5)),(j,j):(one,F(4,5)),(j,i):(h,F(2*sg,5)),(i,j):(rinv(h),F(2*sg,5))};R=plus(diag([i,j]),Q,-1)
            assert times(Q,Q)==Q and times(R,R)==R and not times(Q,R)
            z=len(lab);lab.extend([Q,R]);ec[key,sg]=z;cert.append({z:1,z+1:1,i:-1,j:-1})
        cert.append({ec[key,1]:1,ec[key,-1]:1,i:-F(2,5),j:-F(8,5)})
    for T in faces:
        vs=[e[1] for e in T];Q={(i,i):(one,F(1,3)) for i in vs}
        for e in T:
            _,i,j=e;h=get(e);Q[j,i]=(h,F(1,3));Q[i,j]=(rinv(h),F(1,3))
        R=plus(diag(vs),Q,-1);assert times(Q,Q)==Q and times(R,R)==R and not times(Q,R)
        z=len(lab);lab.extend([Q,R]);tc.append(z);cert.append({z:1,z+1:1,**{i:-1 for i in vs}})
        c={z:1,**{i:-F(1,3) for i in vs}}
        for key,_,_ in T:c[ec[key,1]]=-F(5,12);c[ec[key,-1]]=F(5,12)
        cert.append(c)
    c={}
    for a,s in [(6,1),(-6,1),(1,-F(4,5)),(-1,-F(4,5)),(0,-F(3,5))]:
        key=special[a][0];c[ec[key,1]]=s;c[ec[key,-1]]=-s
    cert.append(c)
    mom=Pmom if mode=='p' else Qmom
    # Direct weighted trace of all matching ordered blocks, with exact transport products.
    # Build via inverted physical-block index to skip only provably disjoint zero pairs.
    loc={}
    for idx,Q in enumerate(lab):
        for ij,v in Q.items():loc.setdefault(ij,[]).append((idx,v))
    G={}
    for (i,j),lst in loc.items():
        for a,(h,v) in lst:
            for b,(g,w) in loc.get((j,i),[]):
                if a>b:continue
                f,p=mult(h,g);assert abs(f) in mom
                val=v*w*mom[abs(f)]*F(trp(p),d)
                G[a,b]=G.get((a,b),F(0))+val
    G={k:v for k,v in G.items() if v}
    assert all(0<v<=2 for v in G.values())
    def gv(i,j):return G.get((min(i,j),max(i,j)),F(0))
    for c in cert:assert sum(a*b*gv(i,j) for i,a in c.items() for j,b in c.items())==0
    for z in [*ec.values(),*tc]:assert gv(z,z+1)==0
    for i,j in combinations_with_replacement(range(n),2):assert gv(i,j)==(i==j)
    return G,lab,cert

cases=[('central C2',1,[],[(-1,)]),('J killed',1,[(1,)],None),('C2 times S3',3,[(2,2),(3,3,3),(2,3,2,3),(1,2,-1,-2),(1,3,-1,-3)],[(-1,-2,-3),(2,1,3),(2,3,1)])]
for name,k,rels,gens in cases:
    ch=chart(k,rels);a,lab,cert=branch(ch,[(1,)]*k,'p');n,e,f,*_=ch
    print(name,'vertices/edges/faces/labels/upperGram/nnz/identities',n,len(e),len(f),len(lab),len(lab)*(len(lab)+1)//2,len(a),len(cert),flush=True)
    if gens:
        b,lab2,cert2=branch(ch,gens,'q');assert a==b and len(lab)==len(lab2) and cert==cert2
        print('FULL BRANCH GRAM EQUALITY',name,len(lab)*(len(lab)+1)//2,flush=True)
