const assert=require('node:assert/strict');
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function Q(a,b=1){a=BigInt(a);b=BigInt(b);assert(b!==0n);if(b<0n){a=-a;b=-b;}let d=gcd(a,b);return [a/d,b/d];}
const A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),N=a=>[-a[0],a[1]],S=(a,b)=>A(a,N(b)),M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),sq=a=>M(a,a),C=(a,b)=>{let x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0;},LE=(a,b)=>assert(C(a,b)<=0),EQ=(a,b)=>assert.deepEqual(a,b),one=Q(1),zero=Q(0);
let bounds=0,sharp=0,normalized=0,chain=0,monotone=0,color=0,central=0,empty=0;
for(let den=2;den<=90;den++)for(let num=1;num<den;num++){
 const y=Q(num,den),t=sq(y),delta=S(one,t),u=D(M(A(one,t),y),Q(16)),L=M(Q(4),u),q=D(y,A(one,y));
 LE(u,D(y,Q(8)));LE(L,D(y,Q(2)));LE(L,q);
 EQ(A(M(Q(2),q),M(D(delta,t),sq(q))),one);bounds++;
 for(let i=0;i<=7;i++){const a=M(L,Q(i,7)),b=M(L,Q(7-i,7));LE(A(A(a,b),M(D(delta,t),M(a,b))),one);normalized++;}
 const F=c=>A(M(t,D(A(one,c),S(one,c))),M(delta,A(one,c)));
 for(let j=1;j<10;j++){
  const c1=Q(j,12),c2=Q(j+1,12);assert(C(F(c1),F(c2))<0);
  EQ(S(D(A(one,c2),S(one,c2)),D(A(one,c1),S(one,c1))),D(M(Q(2),S(c2,c1)),M(S(one,c2),S(one,c1))));monotone++;
 }
 // rational square root of 1+y: v in (1,sqrt(2)).
 const v=Q(den+num,den),yy=S(sq(v),one);
 if(C(yy,zero)>0&&C(yy,one)<0){
  const us=D(S(one,D(one,v)),Q(2)),qq=D(yy,A(one,yy));
  EQ(M(Q(4),M(us,S(one,us))),qq);assert(C(us,Q(1,4))<0);sharp++;
 }
}
function trig(u){return [D(S(one,sq(u)),A(one,sq(u))),D(M(Q(2),u),A(one,sq(u)))];}
for(let seed=1;seed<=200;seed++){
 let cs=one,sn=zero,prod=one;
 for(let j=1;j<=12;j++){
  const [c,s]=trig(Q(1+(seed*j)%7,200)),nc=S(M(cs,c),M(sn,s)),ns=A(M(sn,c),M(cs,s));
  if(C(nc,zero)<=0)break;
  prod=M(prod,c);LE(nc,prod);EQ(A(sq(nc),sq(ns)),one);cs=nc;sn=ns;chain++;
 }
}
// Symbolic determinant sum including unequal diagonal levels.
const Z='0,0,0,0,0',K=c=>new Map(c?[[Z,BigInt(c)]]:[]);
const V=i=>{let x=Array(5).fill(0);x[i]=1;return new Map([[x.join(','),1n]]);};
function pa(a,b){let m=new Map(a);for(const[k,v]of b){let c=(m.get(k)||0n)+v;if(c)m.set(k,c);else m.delete(k);}return m;}
const pn=a=>new Map([...a].map(([k,v])=>[k,-v])),ps=(a,b)=>pa(a,pn(b));
function pm(a,b){let out=K(0);for(const[ka,va]of a)for(const[kb,vb]of b){let x=ka.split(',').map(Number),y=kb.split(',').map(Number),k=x.map((v,i)=>v+y[i]).join(',');out=pa(out,new Map([[k,va*vb]]));}return out;}
const pq=a=>pm(a,a),peq=(a,b)=>assert.deepEqual([...a].sort(),[...b].sort()),sm=a=>a.reduce(pa,K(0));
const [T,U,Vv,G,H]=[0,1,2,3,4].map(V),tuv=pm(T,pm(pq(U),Vv)),tv=pm(T,Vv);
const E=ps(pm(ps(pa(G,tuv),K(1)),ps(pa(H,tv),K(1))),pq(ps(pm(T,pm(U,pa(K(1),Vv))),K(2))));
const O=ps(pm(pa(ps(G,tuv),K(1)),pa(ps(H,tv),K(1))),pm(pq(pm(T,U)),pq(ps(K(1),Vv))));
const expected=pa(pm(K(-2),pm(T,pm(ps(U,K(1)),sm([pm(T,pa(U,K(1))),pm(ps(U,K(1)),Vv),K(-2)])))),pm(K(2),ps(pm(G,H),pq(ps(K(1),T)))));
peq(pa(E,O),expected);
for(let m=3;m<=14;m++)for(let mask=0;mask<(1<<m);mask++){
 const c=Array.from({length:2*m},(_,i)=>i<m?!!(mask&(1<<i)):!(mask&(1<<(i-m))));
 let half=0,full=0;for(let i=0;i<2*m;i++)if(c[i]!==c[(i+1)%(2*m)]){full++;if(i<m)half++;}
 assert(half%2===1&&full===2*half);if(full<=5)assert(full===2);color++;
}
for(let d=30;d<=100;d+=2){const half=d/2;
 for(let L=half+1;3*L<2*d;L++){
  const high=x=>((x%(2*d)+2*d)%(2*d))<=L;
  const low=x=>{x=((x%(2*d)+2*d)%(2*d));return x>=d&&x<=d+L;};
  for(let a=L-half;a<=half;a++)for(let b=a+1;b<=half;b++){
   for(let x=a+half+1;x<a+d;x++)if(high(x)||low(x)){assert(!high(x));central++;}
   for(let y=b+d+1;y<b+3*half;y++)if(high(y)||low(y)){assert(!high(y));central++;}
  }
  for(let a=0;a<L-half;a++)for(let b=half+1;b<=L;b++){
   const gamma=b-a;if(gamma>=half)continue;
   assert(gamma>d-L&&d-L>L/2);
   for(let x=a+half+1;x<a+d;x++)if(high(x)){assert(x>b&&x-b<gamma);empty++;}
   for(let y=b+d+1;y<b+3*half;y++)if(high(y)){let yy=y%(2*d);assert(yy<a&&a-yy<gamma);empty++;}
  }
 }
}
console.log(JSON.stringify({bounds,sharp,normalized,chain,monotone,symbolicParity:1,color,central,empty}));
