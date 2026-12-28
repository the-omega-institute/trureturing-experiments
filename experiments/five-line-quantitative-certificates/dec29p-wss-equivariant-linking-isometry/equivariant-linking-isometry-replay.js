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


const oldDefectCounters={rings:0,profiles:0,enumeratedClasses:0,scaledLevels:0,surgeryIdentities:0,radicalSizeIdentities:0,defectEven:0,defectOdd:0,defectZero:0,cyclicHankelChecks:0,defectCyclotomicSums:0,nonzeroDefectRanks:0,rankFormulaChecks:0,deepZeroRanks:0,shallowPriorLayerPhases:0,oneNearWindow:0};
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

const C={localRings:0,localUnits:0,localSquares:0,principalSquareChecks:0,balancedPerfectForms:0,finiteTowerProfiles:0,finiteElements:0,scaledPhaseTwists:0,blindProfiles:0,visibleProfiles:0,abstractMinCases:0,explicitTowerMin:0,resonantParityProfiles:0,signCongruences:0,coherentSquareRoots:0,coherentProjectionChecks:0,balancedGramChecks:0,explicitTowerGramChecks:0};
for(let [pn,d] of [[3,1],[3,2],[3,3],[3,4],[5,2],[5,3],[7,2],[7,3]]){
 let p=BigInt(pn),n=pn**d,units=[],squares=new Set(),principal=new Set(),perfect=0;
 const decode=z=>Array.from({length:d},(_,i)=>{let v=z%pn;z=Math.floor(z/pn);return v});
 // Arithmetic in F_p[t]/t^d, ordinary multiplication.
 const mul=(a,b)=>Array.from({length:d},(_,i)=>a.slice(0,i+1).reduce((s,x,j)=>(s+x*b[i-j])%pn,0));
 for(let z=0;z<n;z++){let x=decode(z);const gram=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>BigInt(i+j<d?x[i+j]:0)));assert.equal(det(gram)%p!==0n,x[d-1]!==0);C.balancedGramChecks++;if(x[d-1])perfect++;if(x[0]){units.push(x);let y=mul(x,x);squares.add(key(y));if(x[0]===1)principal.add(key(y));C.localUnits++}}
 assert.equal(perfect,units.length);assert.equal(2*squares.size,units.length);assert.equal(principal.size,pn**(d-1));C.localSquares+=squares.size;C.principalSquareChecks+=principal.size;C.balancedPerfectForms+=perfect;C.localRings++;
 if(d===2){let c=2;while(Array.from({length:pn},(_,i)=>i*i%pn).includes(c))c++;let v=inv(BigInt(c),p);assert.ok(!squares.has(key([c,0])));assert.equal(mod(BigInt(c)*v,p),1n);C.abstractMinCases++}
}
function mulMat(A,B,p){return A.map(row=>B[0].map((_,j)=>mod(row.reduce((s,x,i)=>s+x*B[i][j],0n),p)))}
function tr(A){return A[0].map((_,i)=>A.map(row=>row[i]))}
{
 const mod9=9n,A=[[2n,7n],[7n,3n]];let G=group([3n,0n,1n],3,3n,100);assert.equal(G.size,81);let vv=[[1n,0n,0n],[-1n,1n,0n]];for(let i=0;i<2;i++)for(let j=0;j<2;j++){let b=G.keyOf(vv[j]);assert.equal(mod(vv[i].reduce((s,x,k)=>s+x*b[(3-k)%3],0n),81n),9n*A[i][j]);C.explicitTowerGramChecks++}const V=[[1n,3n],[1n,8n]],T=[[0n,6n],[1n,0n]];
 assert.equal(mulMat(mulMat(tr(V),A.map(row=>row.map(x=>2n*x)),mod9),V,mod9).flat().join(','),A.flat().join(','));
 assert.ok(mulMat(V,T,mod9).flat().join(',')!==mulMat(T,V,mod9).flat().join(','));assert.ok((V[0][0]*V[1][1]-V[0][1]*V[1][0])%3n!==0n);C.explicitTowerMin++;
}
for(let [pn,j] of [[3,1],[3,2],[7,1]]){
 let p=BigInt(pn),N=pn**j,profiles=[];
 for(let l=1;l<=6;l++)for(let a=1;a<=2;a++)profiles.push(binP(l,a,p));
 for(let l=1;l<=4;l++)profiles.push(mulPoly(binP(l,1,p),binP(5-l,1,p)));
 if(pn===3&&j===1)profiles.push([3n,0n,1n]);
 let c=2n;while(Array.from({length:pn},(_,i)=>i*i%pn).includes(Number(c)))c++;
 for(let P of profiles){let A=group(P,N,p,5000);if(!A||A.size===1)continue;let M=A.modQ,inv2=inv(2n,M),q=x=>mod(x.rep.reduce((s,a,i)=>s+a*x.k[(N-i)%N],0n)*inv2,M);
  let mult=(x,d)=>key(x.k.map(v=>mod(v*d,M))),kmax=0;while(A.els.some(x=>mult(x,p**BigInt(kmax))!==A.zero))kmax++;
  let cums=[];for(let k=0;k<=kmax+1;k++)cums.push(logp(A.els.filter(x=>mult(x,p**BigInt(k))===A.zero).length,pn));
  let mults=[];for(let k=1;k<=kmax;k++)mults.push(2*cums[k]-cums[k-1]-cums[k+1]);
  let blind=mults.every(m=>m%2===0),all=true;
  for(let k=0;k<=kmax;k++){let nom=new Map(),twist=new Map(),power=p**BigInt(k);for(let x of A.els){let ph=mod(power*q(x),M);polyadd(nom,ph,1n);polyadd(twist,mod(c*ph,M),1n)}
   let a=redCyclo(nom,p,M),b=redCyclo(twist,p,M);let same=a.size===b.size&&[...a].every(([k,v])=>b.get(k)===v);assert.equal(same,mults.reduce((z,m,s)=>z+(((s+1)>k&&(s+1-k)%2===1)?m:0),0)%2===0);
   if(!same)all=false;C.scaledPhaseTwists++}
  assert.equal(all,blind);if(blind)C.blindProfiles++;else C.visibleProfiles++;
  if(P.length===3&&P[0]===3n&&P[1]===0n){assert.equal(A.size,81);assert.ok(blind);}
  C.finiteTowerProfiles++;C.finiteElements+=A.size;
 }
}
// Conditional abstract depth-one resonance parity and exact leading unit congruence.
for(let [pn,s] of [[3,0],[3,1],[3,2],[7,0],[7,1],[11,0]]){
 const p=BigInt(pn),h=pn**s,l=(pn-1)*h,Qp=Q(pn,s+1);
 for(let e=0;e<2*l+2;e++){let i=e%l,k=Math.floor(e/l)+1,P=Qp.slice();P[i]-=(i===0&&k===1?2n:1n)*p**BigInt(k);
  let m=l+e,B=h+m,r=B%l;assert.equal(r%2===0,m%2===1);assert.equal((l-r)%2===0,m%2===1);C.resonantParityProfiles++;
  for(let u of [1n,2n,4n]){let F=mulPoly([u,1n],P),fp=F.reduce((z,c,i)=>z+c*p**BigInt(i),0n);if(m>l){assert.equal(mod(fp/p,p),mod(F[l],p));C.signCongruences++}}
 }
}
// One compatible square root of analytic unit 4(1+T) at small finite modules.
// Use formal sqrt coefficients recurrence, denominators powers of 2, truncate at nilpotence bound.
for(let pn of [3,7,11]){let p=BigInt(pn),M=p**6n;
 let prior=null;for(let N of [pn,pn*pn]){let P=cycMult([0n,1n],N); // T action cyclic group ring
  let mul=(a,b)=>Array.from({length:N},(_,i)=>mod(a.reduce((s,x,j)=>s+x*b[(i-j+N)%N],0n),M)),one=Array(N).fill(0n);one[0]=1n;
  let T=Array(N).fill(0n);T[0]=M-1n;T[1]=1n;
  // Over Z/p^6 finite cyclic group ring, T^m vanishes at h+6H (Fleck-Weisman).
  let bound=N/pn+6*(N-N/pn),v=one,root=Array(N).fill(0n),coeff=1n;
  // sqrt(1+T) coefficients via integral identity c_j=(-1)^(j−1)Catalan(j−1)/2^(2j−1) for j≥1.
  for(let j=0;j<bound;j++){if(j===0)coeff=1n;else{let cat=bin(2*(j-1),j-1)/BigInt(j);coeff=mod(BigInt((-1)**(j-1))*cat*inv(2n**BigInt(2*j-1),M),M)}
    root=root.map((x,i)=>mod(x+2n*coeff*v[i],M));v=mul(v,T)}
  assert.ok(v.every(x=>x===0n));let sq=mul(root,root),want=Array(N).fill(0n);want[1]=4n;assert.equal(sq.join(','),want.join(','));C.coherentSquareRoots++;if(prior){let projected=Array(pn).fill(0n);for(let j=0;j<N;j++)projected[j%pn]=mod(projected[j%pn]+root[j],M);assert.equal(projected.join(','),prior.join(','));C.coherentProjectionChecks++}prior=root;
 }
}
console.log(JSON.stringify(C));
