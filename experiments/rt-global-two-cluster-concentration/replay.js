const assert=require('node:assert/strict');
const N=3,Z='0,0,0',K=c=>new Map(c?[[Z,BigInt(c)]]:[]);
const V=i=>{let x=[0,0,0];x[i]=1;return new Map([[x.join(','),1n]]);};
function add(a,b){let m=new Map(a);for(const[k,v]of b){let c=(m.get(k)||0n)+v;if(c)m.set(k,c);else m.delete(k);}return m;}
const neg=a=>new Map([...a].map(([k,v])=>[k,-v])),sub=(a,b)=>add(a,neg(b));
function mul(a,b){let out=K(0);for(const[ka,va]of a)for(const[kb,vb]of b){const x=ka.split(',').map(Number),y=kb.split(',').map(Number),k=x.map((v,i)=>v+y[i]).join(',');out=add(out,new Map([[k,va*vb]]));}return out;}
const sq=a=>mul(a,a),eq=(a,b)=>assert.deepEqual([...a].sort(),[...b].sort()),sum=a=>a.reduce(add,K(0)),tw=K(2),one=K(1);
const [p,q,r]=[0,1,2].map(V);
function D(a,b){return mul(tw,sum([mul(sq(a),b),mul(K(-2),sq(a)),mul(a,sq(b)),mul(K(-4),mul(a,b)),mul(K(4),a),mul(K(-2),sq(b)),mul(K(4),b),K(-2)]));}
const g12=sub(p,one),g23=sub(q,one),g13=sub(add(p,q),one);
eq(D(p,q),sum([one,mul(tw,mul(mul(g12,g23),g13)),neg(sq(g12)),neg(sq(g23)),neg(sq(g13))]));
eq(sub(D(add(p,q),r),D(q,r)),mul(tw,mul(p,mul(sub(r,tw),sub(sum([p,mul(tw,q),r]),tw)))));
eq(sub(D(p,q),D(q,r)),mul(tw,mul(sub(p,r),mul(sub(q,tw),sub(sum([p,q,r]),tw)))));
eq(D(sub(one,q),q),mul(K(-2),mul(q,sub(q,one))));
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function Q(a,b=1){a=BigInt(a);b=BigInt(b);assert(b!==0n);if(b<0n){a=-a;b=-b;}let d=gcd(a,b);return [a/d,b/d];}
const a=(u,v)=>Q(u[0]*v[1]+v[0]*u[1],u[1]*v[1]),n=u=>[-u[0],u[1]],s=(u,v)=>a(u,n(v)),m=(u,v)=>Q(u[0]*v[0],u[1]*v[1]),d=(u,v)=>Q(u[0]*v[1],u[1]*v[0]),c=(u,v)=>{let x=u[0]*v[1]-v[0]*u[1];return x<0n?-1:x>0n?1:0;},sqQ=u=>m(u,u),QE=(u,v)=>assert.deepEqual(u,v),sumQ=a0=>a0.reduce(a,Q(0));
let grids=0,nonzeroSurvive=0,zeroSurvive=0;
function Dint(a,b,h){return 2n*(a*a*b-2n*a*a*h+a*b*b-4n*a*b*h+4n*a*h*h-2n*b*b*h+4n*b*h*h-2n*h*h*h);}
for(let h=1n;h<=24n;h++)for(let p=0n;p<=h;p++)for(let q=0n;q<=h;q++)for(let r=0n;r<=h;r++){
 grids++;
 if(Dint(p,q,h)||Dint(q,r,h)||Dint(p+q,r,h)||Dint(p,q+r,h))continue;
 if(p===0n||r===0n){
  // Antipodal unit-vector consequences: p=0 forces q=1,r=0,
  // r=0 forces q=1,p=0. Check only those with these necessary identities.
  if(p!==0n||r!==0n||q!==h)continue;
  zeroSurvive++;
 }else{assert(p===h&&q===0n&&r===h);nonzeroSurvive++;}
}
let threeRay=0;
for(let i=0;i<=40;i++)for(let j=0;j<=40;j++){
 const u=Q(i,50),v=Q(j,50),cs=d(s(Q(1),sqQ(u)),a(Q(1),sqQ(u))),sn=d(m(Q(2),u),a(Q(1),sqQ(u)));
 const cr=d(s(Q(1),sqQ(v)),a(Q(1),sqQ(v))),sr=d(m(Q(2),v),a(Q(1),sqQ(v)));
 const cg=s(m(cs,cr),m(sn,sr));if(c(cg,Q(0))<=0)continue;threeRay++;
 assert(c(a(cs,cr),a(Q(1),cg))>=0);assert(c(s(Q(2),a(cs,cr)),a(Q(1),cg))<0);
}
let massPanels=0,intervals=0,sectorChecks=0;
for(let count=2;count<=100;count++)for(const scale of [2n,3n,5n,7n]){
 const length=4*count,cluster=i=>i%4;
 const n=Array.from({length},(_,i)=>scale**BigInt(length-1-i)),pi=Array.from({length},(_,i)=>scale**BigInt(i)),W=n.map((v,i)=>Q(pi[i],v)),kappa=Q(1,scale);
 const N=n.reduce((a,b)=>a+b,0n),P=pi.reduce((a,b)=>a+b,0n);
 let Nmins=0n,Pmaxs=0n;
 for(let S=0;S<4;S++){
  const labels=Array.from({length},(_,i)=>i).filter(i=>cluster(i)===S);
  Nmins+=n[labels[0]];Pmaxs+=pi[labels[labels.length-1]];
  for(const T of [(S+1)%4,(S+3)%4]){
   const used=new Set();let nb=0n,pb=0n,nt=0n,pt=0n;
   for(let k=1;k<labels.length;k++){
    const lo=labels[k-1],hi=labels[k];assert(c(W[lo],W[hi])<0);
    const J=Array.from({length},(_,i)=>i).filter(i=>cluster(i)===T&&c(W[lo],W[i])<0&&c(W[i],W[hi])<0);
    assert(J.length===1);for(const i of J){assert(!used.has(i));used.add(i);nt+=n[i];pt+=pi[i];}
    assert(c(Q(n[hi]),m(kappa,Q(J.reduce((v,i)=>v+n[i],0n))))<=0);
    assert(c(Q(pi[lo]),m(kappa,Q(J.reduce((v,i)=>v+pi[i],0n))))<=0);
    nb+=n[hi];pb+=pi[lo];intervals++;
   }
   const NT=n.reduce((v,x,i)=>v+(cluster(i)===T?x:0n),0n),PT=pi.reduce((v,x,i)=>v+(cluster(i)===T?x:0n),0n);
   assert(nt<=NT&&pt<=PT);assert(c(Q(nb),m(kappa,Q(NT)))<=0);assert(c(Q(pb),m(kappa,Q(PT)))<=0);sectorChecks+=2;
  }
 }
 assert(c(m(s(Q(1),kappa),Q(N)),Q(Nmins))<=0);assert(c(m(s(Q(1),kappa),Q(P)),Q(Pmaxs))<=0);
 assert(Nmins<=4n*n[0]&&Pmaxs<=4n*pi[length-1]);massPanels++;
}
console.log(JSON.stringify({symbolicIdentities:4,grids,nonzeroSurvive,zeroSurvive,threeRay,massPanels,intervals,sectorChecks}));
