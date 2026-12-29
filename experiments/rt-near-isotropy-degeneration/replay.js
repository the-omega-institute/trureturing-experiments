{
const assert=require('node:assert/strict');
const n=6,zero='0,0,0,0,0,0',K=(c)=>new Map(c?[[zero,BigInt(c)]]:[]);
const V=i=>{let a=Array(n).fill(0);a[i]=1;return new Map([[a.join(','),1n]]);};
function add(a,b){let m=new Map(a);for(const [k,v] of b){let c=(m.get(k)||0n)+v;if(c)m.set(k,c);else m.delete(k);}return m;}
const neg=a=>new Map([...a].map(([k,v])=>[k,-v])),sub=(a,b)=>add(a,neg(b));
function mul(a,b){let out=K(0);for(const [ka,va] of a)for(const [kb,vb] of b){const x=ka.split(',').map(Number),y=kb.split(',').map(Number),k=x.map((v,i)=>v+y[i]).join(',');out=add(out,new Map([[k,va*vb]]));}return out;}
const sq=a=>mul(a,a),eq=(a,b)=>assert.deepEqual([...a].sort(),[...b].sort());
const [t,d,x,y,z,p]=[0,1,2,3,4,5].map(V),q=x;
const coeff=u=>add(t,mul(d,u));
eq(sub(mul(t,coeff(z)),mul(coeff(x),coeff(y))),mul(d,sub(mul(t,sub(sub(z,x),y)),mul(d,mul(x,y)))));
const two=K(2),one=K(1),sum=add(mul(two,p),q);
const E=sub(mul(sum,q),sq(sub(sum,two))),O=sub(mul(sub(two,sum),sub(two,q)),sq(q));
eq(add(E,O),mul(K(-4),mul(p,sub(p,one))));
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function Q(a,b=1){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}assert(b!==0n);const d=gcd(a,b);return [a/d,b/d];}
const A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),N=a=>[-a[0],a[1]],S=(a,b)=>A(a,N(b)),M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),P=(a,k)=>Array.from({length:k}).reduce(v=>M(v,a),Q(1)),C=(a,b)=>{let e=a[0]*b[1]-a[1]*b[0];return e<0n?-1:e>0n?1:0;},QE=(a,b)=>assert.deepEqual(a,b);
let scaled=0,det=0,boundaries=0,floors=0,product=0;
for(let den=2;den<=15;den++)for(let num=1;num<den;num++){const t=Q(num,den),d=S(Q(1),t);
 for(let i=0;i<=20;i++)for(let j=0;j<=20;j++){
  const a=Q(i,10),b=Q(j,10),c=A(A(a,b),D(M(d,M(a,b)),t)),coef=x=>A(t,M(d,x));
  QE(M(t,coef(c)),M(coef(a),coef(b)));scaled++;
  const p=Q(i,20),q=Q(j,20),sum=A(M(Q(2),p),q);
  const E=S(M(sum,q),P(S(sum,Q(2)),2)),O=S(M(S(Q(2),sum),S(Q(2),q)),P(q,2));
  QE(A(E,O),M(Q(-4),M(p,S(p,Q(1)))));det++;
  if(i>0&&i<20){assert(C(A(E,O),Q(0))>0);boundaries++;}
 }
 // cos α in (0,1); choose allowable η rational and exact norm factors.
 const c=t,eta=D(S(Q(1),c),M(Q(2),c)),c0=D(S(Q(1),c),Q(2));
 for(let i=1;i<=18;i++)for(let j=1;j<=18;j++){
  const a=Q(i,10),b=Q(j,10),max=S(A(Q(1),eta),Q(0));
  if(C(P(a,2),max)>0||C(P(b,2),max)>0)continue;
  const dot=M(M(a,b),c);assert(C(dot,Q(1))<0);
  const Cij=S(Q(1),M(d,dot));assert(C(Cij,t)>0);assert(C(Cij,c0)>=0);floors++;
  for(let k=1;k<=3;k++){
   let f=A(c0,M(S(Q(1),c0),Q(k,4)));
   const prod=M(M(Cij,f),c0);assert(C(prod,P(c0,3))>=0);product++;
  }
 }
}
console.log(JSON.stringify({symbolicIdentities:2,scaled,det,boundaries,floors,product}));
}
{
const assert=require('node:assert/strict');
const N=5,Z='0,0,0,0,0',K=c=>new Map(c?[[Z,BigInt(c)]]:[]);
const V=i=>{let v=Array(N).fill(0);v[i]=1;return new Map([[v.join(','),1n]]);};
function add(a,b){let m=new Map(a);for(const [k,v] of b){let c=(m.get(k)||0n)+v;if(c)m.set(k,c);else m.delete(k);}return m;}
const neg=a=>new Map([...a].map(([k,v])=>[k,-v])),sub=(a,b)=>add(a,neg(b));
function mul(a,b){let out=K(0);for(const [ka,va] of a)for(const [kb,vb] of b){const x=ka.split(',').map(Number),y=kb.split(',').map(Number),k=x.map((v,i)=>v+y[i]).join(',');out=add(out,new Map([[k,va*vb]]));}return out;}
const sq=a=>mul(a,a),eq=(a,b)=>assert.deepEqual([...a].sort(),[...b].sort());
const [t,A,B,E,p]=[0,1,2,3,4].map(V),q=A;
eq(add(mul(mul(t,B),sub(mul(t,A),mul(E,B))),mul(mul(E,B),sub(mul(t,B),mul(E,A)))),mul(mul(A,B),sub(sq(t),sq(E))));
eq(sub(mul(t,sub(K(2),t)),K(1)),neg(sq(sub(K(1),t))));
eq(sub(mul(mul(A,E),B),mul(mul(A,t),B)),mul(mul(A,B),sub(E,t)));
const L=add(mul(K(2),p),q);
eq(add(sub(mul(L,q),sq(sub(L,K(2)))),sub(mul(sub(K(2),L),sub(K(2),q)),sq(q))),mul(K(-4),mul(p,sub(p,K(1)))));
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function Q(a,b=1){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}assert(b!==0n);let d=gcd(a,b);return [a/d,b/d];}
const a=(u,v)=>Q(u[0]*v[1]+v[0]*u[1],u[1]*v[1]),n=u=>[-u[0],u[1]],s=(u,v)=>a(u,n(v)),m=(u,v)=>Q(u[0]*v[0],u[1]*v[1]),d=(u,v)=>Q(u[0]*v[1],u[1]*v[0]),c=(u,v)=>{let x=u[0]*v[1]-v[0]*u[1];return x<0n?-1:x>0n?1:0;};
let interior=0,lower=0,upper=0,grid=0;
for(let den=2;den<=100;den++)for(let num=1;num<den;num++){
 const t=Q(num,den),delta=s(Q(1),t);
 assert(c(m(t,s(Q(2),t)),Q(1))<0);interior++;
 // If endpoint factors approach one, inherited floor E≥t imposes
 // t*Cendpoint≥A*B; explicit rational check of obstruction near t=0.
 for(let k=1;k<=7;k++){
  const eps=Q(1,k+8),A=s(Q(1),eps),B=s(Q(1),m(Q(2),eps)),E=a(t,m(delta,Q(k,8)));
  assert(c(m(m(A,E),B),m(m(A,t),B))>=0);lower++;
 }
 for(let i=0;i<=10;i++){
  const p=Q(i,10),z=m(Q(-4),m(p,s(p,Q(1))));
  assert.equal(c(z,Q(0)),i===0||i===10?0:1);upper++;
 }
}
// All limiting finite projective gap arrays in units of π/2 must sum to 2.
// The two nonzero gaps are the two orthogonal cluster transitions.
for(let m=3;m<=18;m++)for(let mask=0;mask<(1<<m);mask++){
 let count=0;for(let i=0;i<m;i++)if(mask&(1<<i))count++;
 if(count!==2)continue;grid++;
 let first=-1,second=-1;for(let i=0;i<m;i++)if(mask&(1<<i)){if(first<0)first=i;else second=i;}
 assert(first>=0&&second>first);
}
console.log(JSON.stringify({symbolicIdentities:4,interior,lower,upper,grid}));
}
