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

def widths(r):
 return min(F(2,5),dist(r,1),dist(2*r,0)),min(F(1,5),dist(r,0),dist(2*r,1)),min(F(1,3),dist(r,0),dist(2*r,1))
def profile(r):
 O,S,L=widths(r)
 return max(O,S)+max(O,L)
X={F(1),F(3)}
for segs,cap in [(O,F(2,5)),(E,F(1,5)),(E,F(1,3))]:
 for a,b,m,c in segs:
  X.update([a,b])
  t=(cap-c)/m
  if a<t<b:X.add(t)
X=sorted(X);Y=set(X)
for a,b in zip(X,X[1:]):
 for g in [lambda r:widths(r)[0]-widths(r)[1],lambda r:widths(r)[0]-widths(r)[2]]:
  t=cross(g,lambda r:F(0),a,b)
  if t is not None:Y.add(t)
Y=sorted(Y);C=F(0);panels=0
for k in range(20):
 for a,b in zip(Y,Y[1:]):
  a+=2*k;b+=2*k
  y,z=profile(a),profile(b)
  m=(z-y)/(b-a);c=y-m*a
  for j in (1,2,3):assert profile(a+(b-a)*F(j,4))==m*(a+(b-a)*F(j,4))+c
  C+=F(2,9)*(m*(1/a-1/b)+c*(1/a**2-1/b**2)/2)
  panels+=1
print('C',float(C),'floor',int(C*1000000), 'panels',panels)
H=F(9349587257449726788845537,2708100635659264327680000)
F0=F(51485538080269332999073,8850002077317857280000)
floor=F(int(C*1000000),1000000)
lam=(H+F(1,6)-F(89,27)+F(77,250)+floor)/F0
print('lambda',lam,float(lam))

assert floor==F(69041,1000000) and C>floor
assert lam==F(47382505996031587043458297,393864366314060397442908450)
assert lam>F(1203,10000)
print('PASS exact doubling profile and >12.03 percent')
