from flint import arb,ctx
ctx.prec=120
A=arb(1)/2304
eps=arb(1)/144
# Table 2 of arXiv:2510.01312, ordered as u,c,t,d,s,b,theta23,theta13.
# Each entry is a central value followed by its displayed uncertainty.
columns = [
    [('6.15e-6','.14e-6'),('3.11e-3','.05e-3'),('.8616','.0043'),
     ('1.35e-5','.02e-5'),('2.68e-4','.03e-4'),('1.401e-2','.009e-2'),
     ('.04275','.00042'),('.00377','.00008')],
    [('5.84e-6','.13e-6'),('2.95e-3','.05e-3'),('.8242','.0043'),
     ('1.28e-5','.02e-5'),('2.54e-4','.03e-4'),('1.321e-2','.009e-2'),
     ('.04307','.00042'),('.00380','.00008')],
    [('5.54e-6','.13e-6'),('2.80e-3','.05e-3'),('.7880','.0044'),
     ('1.22e-5','.02e-5'),('2.42e-4','.03e-4'),('1.246e-2','.009e-2'),
     ('.04339','.00042'),('.00383','.00008')],
    [('5.07e-6','.12e-6'),('2.57e-3','.05e-3'),('.7309','.0046'),
     ('1.12e-5','.02e-5'),('2.22e-4','.03e-4'),('1.130e-2','.008e-2'),
     ('.04394','.00043'),('.00388','.00008')]
]
def constraints(data,width):
    bounds=[(arb(c)-width*arb(r)).union(arb(c)+width*arb(r)) for c,r in data]
    l,e,h=bounds
    E,L=(e/h)**2,(l/h)**2
    return (E+L+E*L)/(1+E+L)**2,E*L/(1+E+L)**3,1/(1+E+L)

def possible_band(lo,hi,sl,sh,profile):
    q,p=lo.union(hi),(1-hi).union(1-lo)
    b,c,_,eps=profile
    v=hi/(A+hi);vn=lo/(A+lo)
    xv=vn.union(v)
    av=(A/(A+hi)).union(A/(A+lo))
    tests=[(sl,sh,0)]
    while tests:
        l,h,n=tests.pop()
        s=l.union(h);sc=(1-h).union(1-l)
        x=xv*sc;a=av*sc
        if not (eps*a*x*s).overlaps(c):continue
        R=p*sc;S=(A+q)*s
        den=R+S
        terms=x*s*den+a*x*(R+eps*S)+a*s*(S+eps*R)
        if not (b*den).overlaps(terms):continue
        if n==46:return True
        mid=(l+h)/2
        tests.extend([(l,mid,n+1),(mid,h,n+1)])
    return False

def check(data,width,use_mixing,u_eps,d_eps):
    U,D=constraints(data[:3],width)+(u_eps,),constraints(data[3:6],width)+(d_eps,)
    if use_mixing:
        angles=[arb(c)+width*arb(e) for c,e in data[6:]]
        assert all(arb(c)-width*arb(e)>0 for c,e in data[6:])
        assert max(angles)<arb.pi()/2
        bound=(1-(angles[0].cos()*angles[1].cos())**2).sqrt()+2-U[2]-D[2]
        assert bound<arb('.1')
    splits=[arb(0),arb('.4'),arb('.6'),arb(1)]
    cells=0; tested=0
    Q=[(arb(0),arb(1),0)]
    while Q:
        lo,hi,n=Q.pop()
        ub=[i for i in range(3) if possible_band(lo,hi,splits[i],splits[i+1],U)]
        if ub:
            db=[i for i in range(3) if (not use_mixing or any(abs(i-j)<=1 for j in ub)) and possible_band(lo,hi,splits[i],splits[i+1],D)]
        else:db=[]
        tested+=1
        if not db:cells+=1;continue
        if n==64:
            return None
        mid=(lo+hi)/2
        Q.extend([(lo,mid,n+1),(mid,hi,n+1)])
    return cells


def candidates(inps,width):
    c=constraints(inps,width)[1]
    depths=[]
    for n in range(2,25):
        epsilon=arb(1)/12**(n-1)
        if epsilon<27*c:break
        depths.append((n,epsilon))
    else: raise AssertionError('increase cutoff')
    return depths
for scale,data in zip((1,3),columns[:2],strict=True):
    up=candidates(data[:3],1)
    down=candidates(data[3:6],1)
    assert len(up)==12 and len(down)==7
    for j,eu in up:
        for k,ed in down:
            assert check(data,1,True,eu,ed)
    print(scale,'TeV:',len(up)*len(down),'depth pairs excluded')
