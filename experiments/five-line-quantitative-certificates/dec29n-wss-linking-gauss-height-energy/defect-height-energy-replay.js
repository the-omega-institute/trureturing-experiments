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


const mod=(x,M)=>(x%M+M)%M;
function inv(a,M){let t=0n,n=1n,r=M,s=mod(a,M);while(s){let q=r/s;[t,n]=[n,t-q*n];[r,s]=[s,r-q*s]}assert.equal(r,1n);return mod(t,M)}
function smith(A,p,K){let M=p**BigInt(K),n=A.length;A=A.map(a=>a.map(x=>mod(x,M)));let ans=[];
 for(let i=0;i<n;i++){let v=Infinity,r=i,c=i;for(let j=i;j<n;j++)for(let k=i;k<n;k++){let z=vp(A[j][k],p);if(z<v){v=z;r=j;c=k}}assert.ok(v<K);ans.push(v);[A[i],A[r]]=[A[r],A[i]];for(let j=0;j<n;j++)[A[j][i],A[j][c]]=[A[j][c],A[j][i]];
  let q=p**BigInt(v),MM=M/q,iv=inv(A[i][i]/q,MM);
  for(let j=i+1;j<n;j++){assert.equal(A[j][i]%q,0n);let m=mod((A[j][i]/q)*iv,MM);for(let k=i+1;k<n;k++)A[j][k]=mod(A[j][k]-m*A[i][k],M);A[j][i]=0n}
 }return ans}


const C={panels:0,profiles:0,smithVectors:0,recursiveCumulative:0,graphDimensions:0,oneWindowCertificates:0,axisCounts:0,nearRanks:0,rankOneFixed:0,majorization:0,unitShiftBounds:0,lambdaBelowUpper:0,nonhomogeneousProfiles:0,nearNonhomogeneousCollisions:0,actualHeightChecks:0,directHeightChecks:0,filtrationGapChecks:0,squareEnergyChecks:0,strictHeightProfiles:0,defectJordanElements:0};
function pmod(x,p){return Number(mod(x,p))}
function smithBases(A,p,K){let M=p**BigInt(K),n=A.length;A=A.map(a=>a.map(x=>mod(x,M)));let ans=[];
 let Ufull=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1n:0n)); let V=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1n:0n)),Ui=V.map(a=>a.slice());
 function swapCols(B,i,j){for(let r=0;r<n;r++)[B[r][i],B[r][j]]=[B[r][j],B[r][i]]}
 function addCol(B,i,j,c){for(let r=0;r<n;r++)B[r][i]=mod(B[r][i]+c*B[r][j],p)}
 for(let i=0;i<n;i++){let v=Infinity,r=i,c=i;for(let j=i;j<n;j++)for(let k=i;k<n;k++){let z=vp(A[j][k],p);if(z<v){v=z;r=j;c=k}}assert.ok(v<K);ans.push(v);
  [A[i],A[r]]=[A[r],A[i]];[Ufull[i],Ufull[r]]=[Ufull[r],Ufull[i]];swapCols(Ui,i,r);swapCols(A,i,c);swapCols(V,i,c);
  let q=p**BigInt(v),MM=M/q,iv=inv(A[i][i]/q,MM);
  for(let j=i+1;j<n;j++){assert.equal(A[j][i]%q,0n);let m=mod(A[j][i]/q*iv,MM);for(let k=i+1;k<n;k++)A[j][k]=mod(A[j][k]-m*A[i][k],M);A[j][i]=0n;for(let k=0;k<n;k++)Ufull[j][k]=mod(Ufull[j][k]-m*Ufull[i][k],M);addCol(Ui,i,j,m)}
  for(let j=i+1;j<n;j++){assert.equal(A[i][j]%q,0n);let m=mod(A[i][j]/q*iv,MM);for(let k=i+1;k<n;k++)A[k][j]=mod(A[k][j]-m*A[k][i],M);A[i][j]=0n;addCol(V,j,i,-m)}
  let unit=mod(A[i][i]/q,p);for(let j=0;j<n;j++)Ui[j][i]=mod(Ui[j][i]*unit,p);
 }return {ss:ans,V,Ui,Ufull}}
function rank(cols,dim,p){let n=cols.length,A=Array.from({length:dim},(_,i)=>cols.map(c=>mod(c[i],p))),r=0;for(let j=0;j<n&&r<dim;j++){let k=r;while(k<dim&&!A[k][j])k++;if(k===dim)continue;[A[k],A[r]]=[A[r],A[k]];let u=inv(A[r][j],p);for(let t=j;t<n;t++)A[r][t]=mod(A[r][t]*u,p);for(let i=r+1;i<dim;i++){let c=A[i][j];for(let t=j;t<n;t++)A[i][t]=mod(A[i][t]-c*A[r][t],p)}r++}return r}
function graph(B,k,h){return B.ss.map((s,j)=>Array.from({length:h},(_,i)=>s>=k?B.V[i][j]:0n).concat(Array.from({length:h},(_,i)=>s<=k?-B.Ui[i][j]:0n)))}
function addPoly(a,b){return Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n))}
function scalePoly(a,b){return a.map(x=>x*b)}
function mulPoly(a,b){let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c}
function mono(i,c=1n){return Array.from({length:i+1},(_,j)=>j===i?c:0n)}
function binP(l,a,p){return addPoly([2n*p**BigInt(a)],mono(l))}
function omega(N){return Array.from({length:N+1},(_,i)=>i===0?0n:bin(N,i))}
function evaluate(P,R){let x=R.vec([]);for(let i=P.length-1;i>=0;i--)x=R.add(R.mul(x,R.T),R.vec([P[i]]));return x}
function matrix(w,R){let cols=[],x=w;for(let i=0;i<R.d;i++){cols.push(x);x=R.mul(x,R.T)}return Array.from({length:R.d},(_,i)=>cols.map(c=>c[i]))}
function minSum(v,k){return v.reduce((a,b)=>a+Math.min(b,k),0)}
for(let [pn,j] of [[3,1],[3,2],[3,3],[7,1],[7,2],[11,1]]){
 const p=BigInt(pn),N=pn**j,h=N/pn,H=N-h,R=makeRing(omega(N)),L=makeRing(omega(h)),O=makeRing(Q(pn,j)),wl=omega(h),q=Q(pn,j),profiles=[],seen=new Map();
 for(let d=1;d<=Math.min(2*N,20);d++)for(let a=1;a<=3;a++)profiles.push({P:binP(d,a,p)});
 for(let i=1;i<=9;i++)profiles.push({P:mulPoly(binP(i,1,p),binP(10-i,2,p))});
 if(h>1)for(let d of [1,Math.min(h-1,2)])for(let a of [1,2])for(let delta of [-1,0,1])for(let c of [1,2,pn-1]){
  if(delta!==0&&h===1)continue;let K=binP(d,a,p),M=2*H+delta,U=[BigInt(c),1n];
  let P=addPoly(mulPoly(q,K),mulPoly(wl,mulPoly(mono(M-h),U)));profiles.push({P,want:M});
 }
 for(let f of profiles){let P=f.P,lambda=P.findIndex(x=>x%p!==0n),full=evaluate(P,R),lo=evaluate(P,L),up=evaluate(P,O),M=Math.min(...up.map((x,i)=>H*vp(x,p)+i));assert.ok(Number.isFinite(M));
  if(f.want!==undefined)assert.equal(M,f.want);assert.ok(lambda>=0);
  let A=smithBases(matrix(full,R),p,30),B=smithBases(matrix(lo,L),p,30),D=smithBases(matrix(up,O),p,30);
  let direct=B.ss.concat(D.ss).sort((a,b)=>a-b),x=A.ss,y=B.ss;assert.ok(x.every((z,i)=>Math.abs(z-direct[i])<=1));
  assert.equal(x.reduce((a,b)=>a+b,0),direct.reduce((a,b)=>a+b,0));assert.ok(x.filter((z,i)=>z>direct[i]).length<=h&&x.filter((z,i)=>z<direct[i]).length<=h);C.unitShiftBounds++;
  assert.equal(x.filter(z=>z>0).length,Math.min(lambda,N));
  let near=[],nonhom=y.some(z=>z!==y[0]);if(nonhom)C.nonhomogeneousProfiles++;
  let rankAt=-1; const r0=Math.min(lambda,h),Ilo=[],Icur=[];let totalDefect=0,strictHeight=false;const P_low=lo;
  for(let z=0;z<r0;z++){let c=L.pow(L.T,h-r0+z),v=L.mul(P_low,c);assert.ok(v.every(x=>x%p===0n));let u=v.map(x=>x/p);Ilo.push(u);Icur.push(R.mul(evaluate(u,R),evaluate(q,R)));C.defectJordanElements++}
  function member(v,F,k){return F.Ufull.every((row,i)=>{let z=row.reduce((s,c,j)=>s+c*v[j],0n);return z%p**BigInt(Math.min(k,F.ss[i]))===0n})}
  for(let k=1;k<=Math.max(...x,...direct)+2;k++){
   let gl=graph(B,k,h),gu=graph(D,k,h),rl=rank(gl,2*h,p),ru=rank(gu,2*h,p);assert.equal(rl,h);assert.equal(ru,h);C.graphDimensions+=2;
   let delta=rank(gl.concat(gu),2*h,p)-h;
   assert.ok(delta>=0&&delta<=Math.min(lambda,h));let pred=minSum(y,k)+Math.min(M,H*k)-delta;assert.equal(minSum(x,k),pred);assert.ok(minSum(x,k)<=minSum(direct,k));let all=gl.concat(gu),uActual=Icur.filter(v=>member(v,A,k)).length,vActual=Ilo.filter((v,j)=>member(v,B,k)&&M-r0+j>=k*H).length;
    let projection=rank(all.map(c=>c.slice(h)),h,p),uGraph=h+delta-projection,vFormula=Math.min(y.filter(s=>s>k).length,Math.max(0,Math.min(r0,M-k*H)));
    assert.equal(uActual,uGraph);assert.equal(vActual,vFormula);assert.equal(uActual-vActual,delta);assert.ok(uActual>=vActual);totalDefect+=delta;if(delta)strictHeight=true;C.actualHeightChecks++;C.directHeightChecks++;C.filtrationGapChecks++;C.recursiveCumulative++;C.majorization++;
   if(M>=k*H+h){assert.equal(delta,y.filter(s=>s<=k).length);C.axisCounts++}
   else if(M<=k*H-h){assert.equal(delta,y.filter(s=>s>=k).length);C.axisCounts++}
   else{near.push(k);rankAt=delta;C.nearRanks++;if(k===1){assert.equal(delta,y.filter(s=>s>0).length+Math.min(M,H)-Math.min(lambda,N));C.rankOneFixed++}}
  }
  assert.ok(near.length<=1);assert.equal(x.reduce((s,a)=>s+a*a,0)-direct.reduce((s,a)=>s+a*a,0),2*totalDefect);C.squareEnergyChecks++;if(strictHeight)C.strictHeightProfiles++;C.oneWindowCertificates++;
  if(lambda<H){assert.equal(M,lambda);let z=y.filter(s=>s>0).map(s=>s+1).concat(Array(lambda-Math.min(lambda,h)).fill(1),Array(N-lambda).fill(0)).sort((a,b)=>a-b);assert.equal(z.join(','),x.join(','));C.lambdaBelowUpper++}
  if(nonhom&&near.length&&near[0]>=2){let key=lambda+':'+M+':'+y.join(',');if(seen.has(key)){let old=seen.get(key);if(old.rank!==rankAt){assert.ok(old.vector!==x.join(','));C.nearNonhomogeneousCollisions++}}else seen.set(key,{rank:rankAt,vector:x.join(',')})}
  C.profiles++;C.smithVectors++;
 }C.panels++;
}
console.log(JSON.stringify(C));
