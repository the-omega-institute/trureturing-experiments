from fractions import Fraction as F
def dist(x,par):
    k=int(x)
    return min(abs(x-j) for j in range(k-3,k+4) if j%2==par)
def cross(g,h,a,b):
    ga=g(a)-h(a);gb=g(b)-h(b)
    if ga*gb<0:return a+(b-a)*(-ga)/(gb-ga)
def build(par):
    f=lambda r:dist(r,par)
    g=lambda r:dist(2*r,1-par)
    # All distance-to-lattice zeros/vertices on [1,3].
    xs=[F(1),F(3,2),F(2),F(5,2),F(3)]
    zs=set(xs)
    for a,b in zip(xs,xs[1:]):
        r=cross(f,g,a,b)
        if r is not None:zs.add(r)
    zs=sorted(zs);out=[]
    for a,b in zip(zs,zs[1:]):
        y,z=min(f(a),g(a)),min(f(b),g(b))
        m=(z-y)/(b-a);c=y-m*a
        assert all(min(f(a+(b-a)*F(j,4)),g(a+(b-a)*F(j,4)))==m*(a+(b-a)*F(j,4))+c for j in (1,2,3))
        if out and out[-1][2:]==(m,c):out[-1]=(out[-1][0],b,m,c)
        else:out.append((a,b,m,c))
    return out
O=build(1);E=build(0)
assert O==[(F(1),F(5,3),1,-1),(F(5,3),F(2),-2,4),(F(2),F(7,3),2,-4),(F(7,3),F(3),-1,3)]
assert E==[(F(1),F(3,2),-2,3),(F(3,2),F(5,3),2,-3),(F(5,3),F(2),-1,2),(F(2),F(7,3),1,-2),(F(7,3),F(5,2),-2,5),(F(5,2),F(3),2,-5)]
# Each periodic segment shifted by 2n; integrate its clipped width / r³.
rows=0
def J(A,cap,N,par):
    global rows
    out=F(0)
    for n in range(N):
        for a,b,m,c in A:
            a+=2*n;b+=2*n;c-=2*n*m
            root=(cap-c)/m
            xs=sorted({a,b}|({root} if a<root<b else set()))
            for l,r in zip(xs,xs[1:]):
                if m*(l+r)/2+c>cap: mm,cc=0,cap
                else:mm,cc=m,c
                for j in (0,1,2,3,4):
                    z=l+(r-l)*F(j,4)
                    assert mm*z+cc==min(cap,dist(z,par),dist(2*z,1-par))
                out+=mm*(1/l-1/r)+cc*(1/l**2-1/r**2)/2
                rows+=1
    return out
C=F(2,9)*J(O,F(2,5),20,1)+F(1,9)*(J(E,F(1,5),20,0)+J(E,F(1,3),20,0))
assert C>F(507,10000)
H=F(9349587257449726788845537,2708100635659264327680000)
F0=F(51485538080269332999073,8850002077317857280000)
lam=(H+F(1,6)-F(89,27)+F(77,250)+F(507,10000))/F0
assert lam==F(1845630966082636914704353,15754574652562415897716338)
assert lam>F(1171,10000)
print('PASS partial-width reflection rational segments',rows,'C>507/10000', 'lambda>',lam)
