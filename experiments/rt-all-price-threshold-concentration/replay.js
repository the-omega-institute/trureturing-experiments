const assert=require('node:assert/strict');
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function Q(a,b=1){a=BigInt(a);b=BigInt(b);assert(b!==0n);if(b<0n){a=-a;b=-b;}let d=gcd(a,b);return [a/d,b/d];}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>{let x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0;},min=(a,b)=>cmp(a,b)<=0?a:b,max=(a,b)=>cmp(a,b)>=0?a:b,zero=Q(0),one=Q(1),eq=(a,b)=>assert.deepEqual(a,b),le=(a,b)=>assert(cmp(a,b)<=0),sum=a=>a.reduce(add,zero),mass=(n,pi,s)=>min(mul(n,s),pi);
let grouping=0,scaleChecks=0,brackets=0,intervals=0,thresholdSums=0,zeroChecks=0,sideChecks=0;
for(let seed=1;seed<=80;seed++)for(let K=2;K<=8;K++){
 const r=Q(1,seed+2),t=Q(seed+1,seed+2),k=Q(3),Cab=Q(3,2),na=Q(2),Cmax=Q(2),kap=mul(r,Cmax);
 let Lab=zero,Lib=[],Lai=[];
 for(let i=0;i<K;i++){
  let ab=zero,ib=zero,ai=zero;
  for(let j=1;j<=4;j++){
   const za=Q(1+(i+j+seed)%7,3),zb=Q(1+(i+2*j+seed)%9,4),zi=mul(div(add(za,zb),r),Q(2+j,3));
   le(add(za,zb),mul(r,zi));ab=add(ab,mul(za,zb));ib=add(ib,mul(zi,zb));ai=add(ai,mul(za,zi));
  }
  le(ab,mul(r,min(ib,ai)));Lab=add(Lab,ab);
  Lib.push(add(ib,Q(i+1,10)));Lai.push(add(ai,Q(seed%7+1,11)));grouping++;
 }
 le(Lab,mul(r,sum(Lib.map((v,i)=>min(v,Lai[i])))));grouping++;
 // Synthetic accounting: positive literal coefficient factors only.
 const pib=div(mul(t,Lab),mul(mul(Cab,k),na)),s0=div(pib,na);
 let ns=[],ps=[];
 for(let i=0;i<K;i++){
  const Cib=Q(seed+3+i,seed+3),Cai=Q(seed+4+i,seed+4);
  const ci=min(Cib,Cmax),ca=min(Cai,Cmax);
  const ni=div(mul(t,Lib[i]),mul(mul(ci,k),pib)),pi=div(mul(t,Lai[i]),mul(mul(ca,k),na));
  ns.push(ni);ps.push(pi);
  eq(Lib[i],mul(div(ci,t),mul(k,mul(ni,pib))));eq(Lai[i],mul(div(ca,t),mul(k,mul(na,pi))));grouping+=2;
 }
 le(pib,mul(kap,sum(ns.map((x,i)=>mass(x,ps[i],s0)))));grouping++;
 for(let num=1;num<=15;num++){
  const s=mul(s0,Q(num,7));
  if(cmp(s,s0)<=0)for(let i=0;i<K;i++){le(mul(div(s,s0),mass(ns[i],ps[i],s0)),mass(ns[i],ps[i],s));scaleChecks++;}
  else for(let i=0;i<K;i++){le(mass(ns[i],ps[i],s0),mass(ns[i],ps[i],s));scaleChecks++;}
  le(min(mul(na,s),pib),mul(kap,sum(ns.map((x,i)=>mass(x,ps[i],s)))));scaleChecks++;
 }
}
for(let count=2;count<=32;count++)for(const scale of [2n,3n,5n]){
 const L=4*count,cluster=i=>i%4,n=Array.from({length:L},(_,i)=>Q(scale**BigInt(L-1-i))),pi=Array.from({length:L},(_,i)=>Q(scale**BigInt(i))),W=n.map((x,i)=>div(pi[i],x)),kap=Q(1,scale);
 const thresholds=[div(W[0],Q(2)),mul(W[L-1],Q(2)),...W];
 for(let i=0;i<L-1;i++)thresholds.push(mul(W[i],Q(scale)));
 // Subsample exact thresholds as count grows, preserving all boundary types.
 const ss=thresholds.filter((_,i)=>i%Math.max(1,Math.floor(count/3))===0);
 for(const s of ss){
  const M=n.map((x,i)=>mass(x,pi[i],s)),tot=sum(M);let reps=[];
  for(let S=0;S<4;S++){
   const T=(S+1)%4,labels=Array.from({length:L},(_,i)=>i).filter(i=>cluster(i)===S);
   const below=labels.filter(i=>cmp(W[i],s)<=0),above=labels.filter(i=>cmp(W[i],s)>0);
   const rep=below.length&&above.length?(cmp(M[below.at(-1)],M[above[0]])>=0?below.at(-1):above[0]):(below.length?below.at(-1):above[0]);
   reps.push(rep);let used=new Set(),lhs=zero,rhs=zero;
   for(let j=0;j<labels.length-1;j++){
    const b=labels[j],a=labels[j+1];
    const J=Array.from({length:L},(_,i)=>i).filter(i=>cluster(i)===T&&cmp(W[b],W[i])<0&&cmp(W[i],W[a])<0);
    assert(J.length===1);for(const i of J){assert(!used.has(i));used.add(i);}
    const l=cmp(W[a],s)<=0?M[b]:cmp(W[b],s)>0?M[a]:min(M[a],M[b]);
    const rr=sum(J.map(i=>M[i]));le(l,mul(kap,rr));lhs=add(lhs,l);rhs=add(rhs,rr);intervals++;
   }
   eq(add(lhs,M[rep]),sum(labels.map(i=>M[i])));
   const target=sum(M.filter((_,i)=>cluster(i)===T));le(rhs,target);le(lhs,mul(kap,target));brackets++;
  }
  const repMass=sum(reps.map(i=>M[i]));
  le(mul(add(one,Q(-1,scale)),tot),repMass);
  le(repMass,mul(Q(4),M.reduce(max,zero)));thresholdSums++;
 }
}
for(let seed=1;seed<=70;seed++)for(let j=1;j<=20;j++){
 const t=Q(seed,seed+1),k=Q(j+1),no=Q(seed%5+1),po=Q(seed+j,3),ni=Q(j%7+1),pi=Q(2*j+seed,5),Wo=div(po,no),Wi=div(pi,ni);
 if(cmp(Wi,Wo)!==0){
  const Lio=cmp(Wi,Wo)>0?div(mul(k,mul(ni,po)),t):div(mul(k,mul(no,pi)),t);
  eq(Lio,mul(div(mul(k,no),t),mass(ni,pi,Wo)));zeroChecks++;
 }
 const p=Q(j+10,j+11),qm=div(one,p),Mplus=Q(seed+j,7),Mminus=div(mul(p,Mplus),qm);
 eq(mul(p,Mplus),mul(qm,Mminus));sideChecks++;
}
console.log(JSON.stringify({grouping,scaleChecks,brackets,intervals,thresholdSums,zeroChecks,sideChecks}));
