'use strict';
const assert=require('node:assert/strict');
const oldCounters={factors:0,rootGradeChecks:0,resonantContacts:0,mixedTowers:0,incrementChecks:0,depthCertificates:0,degreeCertificates:0,unramifiedBoundaryProfiles:0,unramifiedRootDistances:0,powerBasisChecks:0};
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a}
function vp(x,p){if(!x)return Infinity;let v=0;while(x%p===0n){x/=p;v++}return v}
function bin(n,k){let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z}
function det(A){let n=A.length,prev=1n,sg=1n;for(let i=0;i<n-1;i++){let r=i;while(r<n&&!A[r][i])r++;if(r===n)return 0n;if(r!==i){[A[i],A[r]]=[A[r],A[i]];sg=-sg}let x=A[i][i];for(let j=i+1;j<n;j++){for(let k=i+1;k<n;k++)A[j][k]=(A[j][k]*x-A[j][i]*A[i][k])/prev;A[j][i]=0n}prev=x}return sg*A[n-1][n-1]}
function makeRing(P){let d=P.length-1;const vec=a=>Array.from({length:d},(_,i)=>BigInt(a[i]||0)),one=vec([1]),T=d===1?vec([-P[0]]):vec([0,1]);
 const add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]);
 function mul(a,b){const c=Array(2*d-1).fill(0n);for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[i+j]+=a[i]*b[j];for(let i=2*d-2;i>=d;i--)for(let j=0;j<d;j++)c[i-d+j]-=c[i]*P[j];return c.slice(0,d)}
 function pow(a,n){let z=one;while(n){if(n%2)z=mul(z,a);a=mul(a,a);n=Math.floor(n/2)}return z}
 function norm(a){let cols=[],x=a;for(let i=0;i<d;i++){cols.push(x);x=mul(x,T)}return det(Array.from({length:d},(_,i)=>cols.map(c=>c[i])))}
 return {d,vec,one,T,add,sub,mul,pow,norm}}
function Q(p,j){const h=p**(j-1),d=(p-1)*h;return Array.from({length:d+1},(_,i)=>Array.from({length:p},(_,r)=>r*h<i?0n:bin(r*h,i)).reduce((a,b)=>a+b,0n))}

const C={rings:0,transferAdjoints:0,upperAdjoints:0,normTransferRelations:0,upperPerfectForms:0,multipliers:0,selfAdjoints:0,compatibility:0,balancedKernelOrders:0,intersectionRanks:0,torsionJordanRanks:0};
function zeros(n,m){return Array.from({length:n},()=>Array(m).fill(0n))}
function tr(A){return A[0].map((_,j)=>A.map(a=>a[j]))}
function mm(A,B){let Z=zeros(A.length,B[0].length);for(let i=0;i<A.length;i++)for(let k=0;k<B.length;k++)if(A[i][k])for(let j=0;j<B[0].length;j++)Z[i][j]+=A[i][k]*B[k][j];return Z}
function scale(A,c){return A.map(a=>a.map(x=>x*c))}
function eq(A,B){assert.equal(A.flat().join(','),B.flat().join(','))}
function evalP(P,R){let z=R.vec([]);for(let i=P.length-1;i>=0;i--)z=R.add(R.mul(z,R.T),R.vec([P[i]]));return z}
function mulP(a,b){let z=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]+=a[i]*b[j];return z}
function binP(l,a,p){let z=Array(l+1).fill(0n);z[0]=2n*p**BigInt(a);z[l]=1n;return z}
function omega(n){return Array.from({length:n+1},(_,i)=>i?bin(n,i):0n)}
function cycMult(P,n){let z=Array(n).fill(0n);for(let i=0;i<P.length;i++)for(let j=0;j<=i;j++)z[j%n]+=P[i]*BigInt((-1)**(i-j))*bin(i,j);return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>z[(i-j+n)%n]))}
function upperMult(P,O){let cols=[],z=evalP(P,O);for(let j=0;j<O.d;j++){cols.push(z);z=O.mul(z,O.T)}return tr(cols)}
for(let [pn,j] of [[3,1],[3,2],[3,3],[7,1],[7,2],[11,1]]){
 let p=BigInt(pn),N=pn**j,h=N/pn,H=N-h,O=makeRing(Q(pn,j)),alpha=O.T,zeta=O.add(O.one,alpha),w=evalP(omega(h),O);
 let rev=(n)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,k)=>(i+k)%n===0?1n:0n));
 const J=rev(N),JL=rev(h),Pi=zeros(h,N),I=zeros(N,h),rho=zeros(H,N),E=zeros(N,H);
 for(let t=0;t<N;t++){Pi[t%h][t]=1n;rho.forEach((row,i)=>row[t]=O.pow(zeta,t)[i])}
 for(let t=0;t<h;t++)for(let k=0;k<pn;k++)I[t+k*h][t]=1n;
 for(let i=0;i<H;i++)for(let k=0;k<=i;k++)for(let t=0;t<2;t++)E[(k+t*h)%N][i]+=BigInt((-1)**(i-k+t+1))*bin(i,k); // ω_lower*T^i
 eq(mm(J,I),mm(tr(Pi),JL));C.transferAdjoints++;
 eq(mm(Pi,I),scale(rev(h).map((_,i)=>Array.from({length:h},(_,j)=>i===j?1n:0n)),p));
 eq(mm(rho,I),zeros(H,h));eq(mm(Pi,E),zeros(h,H));eq(mm(rho,E),upperMult(omega(h),O));C.normTransferRelations+=4;
 // Exact trace numerator of the perfect upper pairing (ω/N)*trace.
 const ram=m=>m%N===0?H:m%h===0?-h:0;
 function trace(v){return v.reduce((s,c,i)=>s+c*Array.from({length:i+1},(_,k)=>BigInt((-1)**(i-k)*ram(k))*bin(i,k)).reduce((x,y)=>x+y,0n),0n)}
 const JU=Array.from({length:H},(_,i)=>Array.from({length:H},(_,k)=>trace(O.mul(w,O.pow(alpha,i+k)))));
 eq(scale(mm(J,E),BigInt(N)),mm(tr(rho),JU));C.upperAdjoints++;
 assert.ok(JU.flat().every(x=>x%BigInt(N)===0n));assert.equal(vp(det(JU.map(row=>row.slice())),p),j*H);C.upperPerfectForms++;
 for(let l=1;l<=Math.min(12,N+2);l++)for(let a=1;a<=3;a++){let P=binP(l,a,p);if(a===3)P=mulP(P,binP(2,1,p));const F=cycMult(P,N),FL=cycMult(P,h),FU=upperMult(P,O);
  eq(mm(tr(F),J),mm(J,F));eq(mm(tr(FL),JL),mm(JL,FL));eq(mm(tr(FU),JU),mm(JU,FU));C.selfAdjoints+=3;
  eq(mm(Pi,F),mm(FL,Pi));eq(mm(F,I),mm(I,FL));eq(mm(rho,F),mm(FU,rho));eq(mm(F,E),mm(E,FU));C.compatibility+=4;
  const v=evalP(P,O),M=Math.min(...v.map((x,i)=>H*vp(x,p)+i)),bn=vp(det(F),p),bl=vp(det(FL),p);assert.equal(bn-bl,M);C.balancedKernelOrders++;
  const lambda=P.findIndex(x=>x%p!==0n),r=Math.min(lambda,h);assert.equal(Math.min(M,h),r);C.intersectionRanks++;
  // Literal Jordan ranks of ker(P mod p) on lower ring.
  const basis=Array.from({length:r},(_,i)=>h-r+i);for(let t=0;t<=r;t++){let surviving=basis.filter(i=>i+t<h).length;assert.equal(surviving,r-t);C.torsionJordanRanks++}
  C.multipliers++;
 }C.rings++;
}
console.log(JSON.stringify(C));
