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


const C={rings:0,profiles:0,enumeratedClasses:0,scaledLevels:0,surgeryIdentities:0,radicalSizeIdentities:0,defectEven:0,defectOdd:0,defectZero:0,cyclicHankelChecks:0,defectCyclotomicSums:0,nonzeroDefectRanks:0,rankFormulaChecks:0,deepZeroRanks:0,shallowPriorLayerPhases:0,oneNearWindow:0};
const mod=(x,M)=>(x%M+M)%M;
function inv(a,M){let t=0n,n=1n,r=M,s=mod(a,M);while(s){let q=r/s;[t,n]=[n,t-q*n];[r,s]=[s,r-q*s]}assert.equal(r,1n);return mod(t,M)}
function zeros(n,m){return Array.from({length:n},()=>Array(m).fill(0n))}
function mulPoly(a,b){let z=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]+=a[i]*b[j];return z}
function binP(l,a,p){let z=Array(l+1).fill(0n);z[0]=2n*p**BigInt(a);z[l]=1n;return z}
function cycMult(P,n){let z=Array(n).fill(0n);for(let i=0;i<P.length;i++)for(let j=0;j<=i;j++)z[j%n]+=P[i]*BigInt((-1)**(i-j))*bin(i,j);return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>z[(i-j+n)%n]))}
function adj(A){let n=A.length; if(n===1)return [[1n]];return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt((-1)**(i+j))*det(A.filter((_,r)=>r!==j).map(row=>row.filter((_,c)=>c!==i)))))}
const key=a=>a.join(',');
function group(P,n,p,cap){let F=cycMult(P,n),D=det(F.map(r=>r.slice())),b=vp(D,p);if(!Number.isFinite(b)||p**BigInt(b)>BigInt(cap))return null;
 let modQ=p**BigInt(b);if(modQ===1n){let rep=Array(n).fill(0n),k=rep.slice(),obj={rep,k,key:key(k)};return {n,b,modQ,size:1,els:[obj],keyOf:x=>k,zero:key(k)}}
 let adjF=adj(F),iv=inv(D/modQ,modQ);
 let keyOf=x=>adjF.map(row=>mod(row.reduce((s,c,i)=>s+c*x[i],0n)*iv,modQ)),z=Array(n).fill(0n),gens=Array.from({length:n},(_,i)=>keyOf(Array.from({length:n},(_,j)=>i===j?1n:0n)));
 let els=[{rep:z,k:z,key:key(z)}],seen=new Set([key(z)]);
 for(let i=0;i<els.length;i++)for(let j=0;j<n;j++){let x=els[i],k=x.k.map((v,t)=>mod(v+gens[j][t],modQ)),s=key(k);if(!seen.has(s)){let rep=x.rep.slice();rep[j]++;seen.add(s);els.push({rep,k,key:s});}}
 assert.equal(BigInt(els.length),modQ);return {n,b,modQ,size:els.length,els,keyOf,zero:key(z)}
}
function logp(n,p){let k=0;while(n%p===0&&n>1){n/=p;k++}assert.equal(n,1);return k}
function polyadd(M,i,c){M.set(i,(M.get(i)||0n)+c)}
function redCyclo(M,p,modulus){if(modulus===1n)return new Map([[0n,M.get(0n)||0n]]);let h=modulus/p,out=new Map();for(let [i,v]of M){i=mod(i,modulus);if(i<(p-1n)*h)polyadd(out,i,v);else{let a=i%h;for(let j=0n;j<p-1n;j++)polyadd(out,a+j*h,-v)}}return new Map([...out].filter(x=>x[1]!==0n))}
function eqPoly(A,B,p,modulus){let x=redCyclo(A,p,modulus),y=redCyclo(B,p,modulus);assert.equal(x.size,y.size);for(let [k,v]of x)assert.equal(v,y.get(k))}
for(let [pn,j] of [[3,1],[3,2],[7,1]]){
 let p=BigInt(pn),N=pn**j,h=N/pn,profiles=[];
 for(let l=1;l<=5;l++)for(let a=1;a<=2;a++)profiles.push(binP(l,a,p));
 profiles.push(mulPoly(binP(1,2,p),binP(2,1,p)));profiles.push(mulPoly(binP(2,1,p),binP(3,1,p)));
 if(pn===3&&j===2){for(let s0 of [0,1,2]){let H=N-h,B=Array(H+s0+1).fill(0n);B[0]=p;B[H+s0]=s0===0?2n:1n;B.large=true;profiles.push(B)}}for(let P of profiles){let A=group(P,N,p,P.large?25000:3000),L=group(P,h,p,3000);if(!A||!L)continue;let M=A.modQ,inv2=M===1n?0n:inv(2n,M),scale=p**BigInt(A.b),find=new Map(A.els.map(v=>[v.key,v]));
  let pair=(x,y)=>mod(x.rep.reduce((s,a,i)=>s+a*y.k[(N-i)%N],0n),M),q=x=>mod(pair(x,x)*inv2,M);
  let mult=(x,c)=>key(x.k.map(v=>mod(v*c,M)));
  let I=[];for(let l of L.els)if(key(l.k.map(v=>mod(v*p,L.modQ)))===L.zero){let x=Array.from({length:N},(_,i)=>l.rep[i%h]);I.push(find.get(key(A.keyOf(x))))}
  let r=logp(I.length,pn),lambda=P.findIndex(x=>x%p!==0n);assert.equal(r,Math.min(lambda,h));
  let perp=A.els.filter(x=>I.every(i=>pair(x,i)===0n));assert.equal(perp.length*I.length,A.size);
  for(let i of I)assert.equal(q(i),0n);
  let tAct=x=>find.get(key(A.keyOf(x.rep.map((v,i)=>x.rep[(i+N-1)%N]-v))));
  function tPow(x,e){while(e--)x=tAct(x);return x}
  let Mupper=A.b-L.b,HH=N-h,near=0;let kmax=0;while(A.els.some(x=>mult(x,p**BigInt(kmax))!==A.zero))kmax++;
  for(let k=0;k<=kmax+1;k++){let pk=p**BigInt(k),lifts=new Map();for(let x of A.els)lifts.set(mult(x,pk),x);
   let IK=I.filter(i=>lifts.has(i.key)),u=logp(IK.length,pn),gs=new Map(),SA=new Map(),SD=new Map(),negG=new Map();
   for(let x of A.els)polyadd(SA,mod(pk*q(x),M),1n);
   for(let x of perp)polyadd(SD,mod(pk*q(x),M),1n);
   for(let [a,n]of SD){assert.equal(n%BigInt(I.length),0n);SD.set(a,n/BigInt(I.length))}
   let qD=i=>mod(pk*q(lifts.get(i.key)),M),bD=(i,j)=>mod(pk*pair(lifts.get(i.key),lifts.get(j.key)),M);
   for(let i of IK){polyadd(gs,qD(i),1n);polyadd(negG,mod(-qD(i),M),1n)}
   let conv=new Map();for(let [a,v]of SA)for(let [b,w]of negG)polyadd(conv,mod(a+b,M),v*w);
   eqPoly(new Map([...SD].map(([a,v])=>[a,v*BigInt(I.length)**2n])),conv,p,M);C.surgeryIdentities++;
   let rad=IK.filter(i=>IK.every(z=>bD(i,z)===0n)),rr=logp(rad.length,pn),d=u-rr;
   let ca=logp(A.els.filter(x=>mult(x,pk)===A.zero).length,pn),cd=logp(perp.filter(x=>I.some(i=>i.key===mult(x,pk))).length/I.length,pn);assert.equal(cd,ca-2*r+u+rr);C.radicalSizeIdentities++;
   let lowerK=L.els.filter(x=>key(x.k.map(v=>mod(v*p**BigInt(k),L.modQ)))===L.zero),lowerKnext=L.els.filter(x=>key(x.k.map(v=>mod(v*p**BigInt(k+1),L.modQ)))===L.zero);
   let Lcount=logp(lowerKnext.length,pn)-logp(lowerK.length,pn),Ucount=Math.min(r,Math.max(0,Mupper-k*HH));let delta=logp(lowerK.length,pn)+Math.min(Mupper,k*HH)-ca;assert.equal(d,delta-Math.abs(Lcount-Ucount));C.rankFormulaChecks++;
   if(k>=1&&Mupper>=k*HH+h){assert.equal(d,0);C.deepZeroRanks++}
   else if(k>=1&&Mupper<=k*HH-h){let priorRank=logp(lowerK.length,pn)-logp(L.els.filter(x=>key(x.k.map(v=>mod(v*p**BigInt(k-1),L.modQ)))===L.zero).length,pn)-Lcount;assert.equal(d,priorRank);let GL=new Map(),lowInv2=L.modQ===1n?0n:inv(2n,L.modQ),lp=(x,y)=>mod(x.rep.reduce((s,a,i)=>s+a*y.k[(h-i)%h],0n),L.modQ);for(let z of lowerK){let num=mod(p**BigInt(k-1)*lp(z,z)*lowInv2,L.modQ);assert.equal(M%L.modQ,0n);polyadd(GL,num*(M/L.modQ),1n)}let amp=p**BigInt(logp(lowerK.length,pn)-u);eqPoly(GL,new Map([...gs].map(([x,v])=>[x,v*amp])),p,M);C.shallowPriorLayerPhases++}
   else if(k>=1)near++;
   let expected=new Map();if(d===0){expected.set(0n,p**BigInt(u));C.defectZero++}
   else{C.nonzeroDefectRanks++;let g=IK.find(x=>tPow(x,u-1).key!==A.zero);assert.ok(g);let c=bD(g,tPow(g,d-1));assert.ok(c!==0n);assert.equal(c%(M/p),0n);let cc=c/(M/p);
    for(let i=0;i<u;i++)for(let j=0;j<u;j++){assert.equal(bD(tPow(g,i),tPow(g,j)),bD(g,tPow(g,i+j)));if(i+j>=d)assert.equal(bD(tPow(g,i),tPow(g,j)),0n);C.cyclicHankelChecks++}
    if(d%2===0){expected.set(0n,p**BigInt(rr+d/2));C.defectEven++}
    else{let amp=p**BigInt(rr+(d-1)/2),unit=mod(cc*inv(2n,p),p);for(let z=0;z<pn;z++)polyadd(expected,mod(unit*BigInt(z*z),p)*(M/p),amp);C.defectOdd++}
   }
   eqPoly(gs,expected,p,M);C.defectCyclotomicSums++;C.scaledLevels++;
  }
  assert.ok(near<=1);C.oneNearWindow++;C.profiles++;C.enumeratedClasses+=A.size;
 }C.rings++;
}
console.log(JSON.stringify(C));
