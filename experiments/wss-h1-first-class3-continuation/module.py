from math import comb
def module(p,M):
 q=p-1;D=q//2;dim=p*D;r0=next(i for i in range(2,p) if len({pow(i,j,p) for j in range(q)})==q);r=next(i for i in range(r0,M,p) if pow(i,q,M)==1)
 def add(x,y):return [(a+b)%M for a,b in zip(x,y)]
 def sm(a,x):return [a*b%M for b in x]
 def wedge(i,j):
  v=[0]*dim;d=(j-i)%p
  if d:
   if d<=D:v[(d-1)*p+i]=1
   else:v[(p-d-1)*p+j]=M-1
  return v
 def beta(v,k=1):
  u=[0]*dim
  for i,a in enumerate(v):u[i//p*p+(i+k)%p]=a
  return u
 def tau(v):
  u=[0]*dim
  for i,a in enumerate(v):
   if a:
    d=i//p+1;x=i%p
    u=add(u,sm(a,wedge(r*x%p,r*(x+d)%p)))
  return u
 def partial(v):
  u=[0]*p
  for i,a in enumerate(v):
   if a:
    d=i//p+1;x=i%p;u[x]=(u[x]-a)%M;u[(x+d)%p]=(u[(x+d)%p]+a)%M
  return u
 def proj(v,a):
  z=[0]*dim
  for i in range(q):z=add(z,sm(pow(r,-a*i,M),v));v=tau(v)
  return sm(pow(q,-1,M),z)
 def inverse(cols):
  # choose pivot rows via column elimination, then reusable coordinates
  k=len(cols);d=len(cols[0]);mat=[[cols[j][i] for j in range(k)]+[int(i==j) for j in range(d)] for i in range(d)]
  for j in range(k):
   l=next(i for i in range(j,d) if mat[i][j]%p);mat[j],mat[l]=mat[l],mat[j]
   mat[j]=sm(pow(mat[j][j],-1,M),mat[j])
   for i in range(d):
    if i!=j and mat[i][j]:mat[i]=add(mat[i],sm(-mat[i][j],mat[j]))
  def coords(v):
   a=[sum(rows[k+i]*v[i] for i in range(d))%M for rows in mat[:k]]
   assert all(sum(cols[j][i]*a[j] for j in range(k))%M==v[i] for i in range(d))
   return a
  return coords
 vs={a:proj(wedge(0,1),a) for a in range(1,q,2)}
 invI=inverse([partial(beta(vs[1],i)) for i in range(q)])
 gs={}
 for a in range(3,q,2):
  cs=invI(partial(vs[a]));v=[0]*dim
  for i,c in enumerate(cs):v=add(v,sm(c,beta(vs[1],i)))
  v=proj(v,a);gs[a]=add(vs[a],sm(-1,v));assert partial(gs[a])==[0]*p
 z=[0]*dim
 for i in range(p):z=add(z,beta(vs[1],i))
 cols=[z]+[beta(gs[a],i) for a in range(3,q,2) for i in range(p)]
 inv=inverse(cols)
 P0=[0]*dim
 for i in range(p):P0=add(P0,wedge(i,(i+1)%p))
 norm=inv(P0);assert norm[0]!=0
 # T^i(e1-e0)
 bs=[]
 for i in range(q):
  v=[0]*p
  for j in range(i+1):
   c=(-1)**(i-j)*comb(i,j);v[(j+1)%p]=(v[(j+1)%p]+c)%M;v[j]=(v[j]-c)%M
  bs.append(v)
 BB={}
 for i in range(q):
  for j in range(q):
   v=[0]*dim
   for x,a in enumerate(bs[i]):
    for y,b in enumerate(bs[j]):
     if a and b:v=add(v,sm(a*b,wedge(x,y)))
   BB[i,j]=inv(v)
 return r,BB,norm
if __name__=='__main__':
 for p in [7,11,13,17]:print(p,module(p,p*p)[2][0])
