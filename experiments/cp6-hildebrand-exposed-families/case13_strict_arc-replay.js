// Exact BigInt audit: actual Case13 arcs, mixed factor winding, determinant and kernels.
"use strict";
const N=6,mod=x=>(x%N+N)%N,ar=(n,f)=>Array.from({length:n},(_,i)=>f(i));
function assert(b,m){if(!b)throw Error(m)}
function perms(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p]))}
const PM={};for(let n of [4,5,6])PM[n]=perms(ar(n,i=>i)).map(p=>[p,(-1n)**BigInt(p.reduce((s,x,i)=>s+p.slice(i+1).filter(y=>y<x).length,0))]);
const Z=[0n,0n],O=[1n,0n],plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[0],-a[1]],sc=(a,k)=>[a[0]*k,a[1]*k],cj=a=>[a[0],-a[1]],eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],non=a=>!eq(a,Z);
const close=(i,j)=>{let d=mod(i-j);if(d>3)d-=6;return(i-j-d)/6};
function detLaur(M,ex){let out=new Map;for(const[p,sg]of PM[6]){let c=sg,e=0;for(let i=0;i<6;i++){if(!M[i][p[i]]){c=0n;break}c*=M[i][p[i]];e+=ex(i,p[i])}if(c)out.set(e,(out.get(e)||0n)+c)}return out}
function polyMul(a,b){let r=new Map;for(let[i,x]of a)for(let[j,y]of b)r.set(i+j,(r.get(i+j)||0n)+x*y);return r}
let counts={panels:0,real:0,mixed:0,winding:0,laurent:0,kernel:0,recovered:0,support:0,exposure:0};
function panel(D,p,q,R,W,isReal){
 const mul=(a,b)=>[a[0]*b[0]-D*a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
 const dot=(a,b)=>a.reduce((v,x,i)=>plus(v,mul(x,b[i])),Z);
 const detK=M=>PM[M.length].reduce((v,[p,s])=>plus(v,sc(p.reduce((x,j,i)=>mul(x,M[i][j]),O),s)),Z);
 let h=p.map((x,i)=>q[i]*q[i]+D*x*x),c=p.map((x,i)=>q[i]*q[i]-D*x*x),u=p.map((x,i)=>2n*x*q[i]);
 let H=h.reduce((a,b)=>a*b,1n);
 const product=(ids)=>ids.reduce((a,i)=>mul(a,[c[mod(i)],u[mod(i)]]),O);
 const den=(ids)=>ids.reduce((a,i)=>a*h[mod(i)],1n);
 const z=product(ar(6,i=>i));
 assert(z[0]*z[0]+D*z[1]*z[1]===H*H,"unit");
 assert(isReal?eq(z,[-H,0n]):z[1]!==0n,"multiplier");
 // All neighboring angles in (0,pi), since their sine sum is positive.
 for(let i=0;i<6;i++)assert(product([i,i+1])[1]>0n,"adjacent pair");
 // Arc sums compared with exact cosine cross products; total below 2pi by construction.
 const selected=ar(6,i=>{let a=[i,i+1,i+2],b=[i+3,i+4,i+5];let x=product(a)[0]*den(b)-product(b)[0]*den(a);assert(x!==0n,"strict");return x<0n});
 assert(selected.filter(Boolean).length===3,"three chosen arcs");
 const G=ar(6,i=>ar(6,j=>{
  let s=mod(i-j),k=mod(j-1);
  if(s===5)return R[i]*(H/h[j])*u[j];
  if(s===1)return R[i]*(H/h[k])*u[k];
  if(s===0)return R[i]*(H/(h[k]*h[j]))*(u[k]*c[j]+c[k]*u[j]);
  return 0n;
 }));
 const coeff=ar(6,j=>({w:W[j],c:ar(6,i=>BigInt(i===j)),j,l:j}));
 // Every larger arc i→i+3 supports neighboring center mixture i+1,i+2.
 for(let i=0;i<6;i++)if(selected[i]){
   let j=mod(i+1),k=mod(i+2);
   coeff.push({w:1n+BigInt(i),c:ar(6,l=>l===j?2n:l===k?3n:0n),j:i+1,l:i+2});counts.mixed++;
 }
 const T=ar(6,j=>ar(6,k=>coeff.reduce((s,t)=>s+t.w*t.c[j]*t.c[k],0n)));
 const terms=coeff.map(t=>({...t,g:ar(6,i=>t.c.reduce((s,x,j)=>s+x*G[i][j],0n))}));
 const A=ar(6,i=>ar(6,k=>terms.reduce((s,t)=>s+t.w*t.g[i]*t.g[k],0n)));
 const S=ar(6,i=>ar(6,j=>{let d=mod(j-i),ids;
   if(d===0)return H;
   if(d===1||d===2)ids=ar(d,k=>i+k);
   if(d===4||d===5)ids=ar(6-d,k=>j+k);
   if(d===3)ids=ar(3,k=>(selected[i]?i:j)+k);
   return (ids.length%2?-1n:1n)*product(ids)[0]*(H/den(ids))
 }));
 for(let t of terms){let x=t.g.map((v,i)=>v/R[i]);assert(x.reduce((s,v,i)=>s+v*S[i].reduce((a,b,j)=>a+b*x[j],0n),0n)===0n,"actual zero exposure");counts.exposure++}

 const exp=(i,k)=>{let d=mod(i-k);if(d===3)d=selected[k]?3:-3;else if(d>3)d-=6;return(i-k-d)/6};
 for(let t of terms){
   let lifts=ar(t.l-t.j+3,n=>t.j-1+n),lift=i=>lifts.find(x=>mod(x)===i);
   for(let i=0;i<6;i++)for(let k=0;k<6;k++)if(t.g[i]*t.g[k]){
     assert(lift(i)!==undefined&&lift(k)!==undefined,"support");
     assert((i-lift(i)-k+lift(k))/6===exp(i,k),"alias");counts.winding++;
   }
 }
 const g=detLaur(G,close),a=detLaur(A,exp),P=-g.get(1),C=g.get(0),dt=detLaur(T,close);
 assert(P>0n&&g.get(-1)===-P,"balanced");
 assert(dt.size===1&&dt.get(0)>0n,"forest gauge");
 let sq=polyMul(g,g);
 for(let e=-6;e<=6;e++){assert((a.get(e)||0n)===dt.get(0)*(sq.get(e)||0n),"det Laurent");counts.laurent++}
 assert(a.get(2)===dt.get(0)*P*P&&a.get(1)===-2n*dt.get(0)*P*C,"ratio");
 assert(C*H===2n*P*z[0],"root");
 assert(C!==2n*P,"invertible untwisted");
 const zp=e=>e===1?z:e===-1?cj(z):[H,0n];
 const M=ar(6,i=>ar(6,j=>sc(zp(exp(i,j)),A[i][j])));
 assert(eq(detK(M),Z),"singular");
 if(!isReal){
  let w;for(let j=0;j<6;j++){
   const col=ar(6,i=>sc(detK(M.filter((_,r)=>r!==j).map(row=>row.filter((_,r)=>r!==i))),(-1n)**BigInt(i+j)));
   if(col.some(non)){w=col;break}
  }
  assert(w&&w.every(non),"rank5");
  M.forEach(row=>assert(eq(dot(row,w),Z),"kernel"));
  for(let j=0;j<6;j++){
   const ids=[mod(j-1),j,mod(j+1)],co=ids.map(i=>mul(zp(-close(i,j)),w[i]));
   const [a,b,d]=co,cr=[b[0]*d[1]-b[1]*d[0],d[0]*a[1]-d[1]*a[0],a[0]*b[1]-a[1]*b[0]];
   assert(cr.every(x=>x!==0n),"rank2");
   for(let k=0;k<3;k++){assert(cr[k]*G[ids[0]][j]===cr[0]*G[ids[k]][j],"recovery");counts.recovered++}
   counts.kernel++;
  }
 }else{
  assert(ar(6,i=>i).every(i=>eq(detK(M.filter((_,r)=>r!==i).map(row=>row.filter((_,r)=>r!==i))),Z)),"rank≤4 PSD principal");
  assert(ar(6,i=>i).some(i=>ar(6,j=>j).some(j=>i<j&&non(detK(M.filter((_,r)=>r!==i&&r!==j).map(row=>row.filter((_,r)=>r!==i&&r!==j)))))),"rank4");
  counts.real++;
 }
 // Actual nonminimal supports cannot include nonadjacent centers: check which unions
 // contain 5 consecutive rows (or all 6).
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if(mod(j-i)!==1&&mod(j-i)!==5){
   let set=new Set([mod(i-1),i,mod(i+1),mod(j-1),j,mod(j+1)]);
   assert(ar(6,k=>k).some(k=>ar(5,l=>mod(k+l)).every(x=>set.has(x))),"five support");
   counts.support++;
 }
 counts.panels++;
}
for(let D of [1n,2n,3n,5n])for(let n=0;n<10;n++){
 let p=ar(6,i=>BigInt(1+(n*3+i*7)%5)),q=ar(6,i=>BigInt(71+(n*5+i*3)%17));
 // total<2 radians via 2 atan(t sqrt D) < 2t sqrt D, each <1/6
 p.forEach((x,i)=>assert(36n*D*x*x<q[i]*q[i],"small sector"));
 panel(D,p,q,ar(6,i=>BigInt(1+(n*7+i*3)%5)),ar(6,i=>BigInt(1+(n*11+i*5)%17)),false);
}
// Genuine nonreal upper-total chart, π<Θ<2π: 1/3<p/q<1/2 implies
// Θ>12(1/3−1/81)>π and Θ<6<2π.
for(let n=0;n<10;n++){
 let p=ar(6,i=>BigInt(25+(n*3+i*7)%5)),q=ar(6,i=>BigInt(64+(n*5+i*3)%8));
 p.forEach((x,i)=>assert(3n*x>q[i]&&2n*x<q[i],"upper sector"));
 panel(1n,p,q,ar(6,i=>BigInt(1+(n*7+i*3)%5)),ar(6,i=>BigInt(1+(n*11+i*5)%17)),false);
}
for(let n=0;n<9;n++){
 let p=ar(6,i=>BigInt(1+(n*3+i*7)%5)),q=ar(6,i=>BigInt(71+(n*5+i*3)%17));
 let x=1n,y=0n,H=1n;
 for(let i=0;i<5;i++){let a=q[i]*q[i]-p[i]*p[i],b=2n*p[i]*q[i];[x,y]=[x*a-y*b,x*b+y*a];H*=q[i]*q[i]+p[i]*p[i]}
 // last angle π−small sum: cos=−x/H, sin=y/H; tan(half)=y/(H−x).
 p[5]=y;q[5]=H-x;assert(p[5]>0n&&q[5]>0n,"last positive");
 panel(1n,p,q,ar(6,i=>BigInt(1+(n*7+i*3)%5)),ar(6,i=>BigInt(1+(n*11+i*5)%17)),true)
}
console.log("PASS",JSON.stringify(counts));
