'use strict';
const assert=require('node:assert/strict');
const C={actualPanels:0,cellMasses:0,cellCoverage:0,substitutionChecks:0,exactNorms:0,localNormValuations:0,sharpNormBounds:0,exactPrimitiveEnergyBounds:0,syntheticThresholds:0,syntheticSubstitutions:0};
const pow=(a,n,M)=>{let r=1n;while(n){if(n%2n)r=r*a%M;a=a*a%M;n/=2n}return r};
const mod=(x,M)=>(x%M+M)%M;
function inv(a,M){let t=0n,n=1n,r=M,s=mod(a,M);while(s){let q=r/s;[t,n]=[n,t-q*n];[r,s]=[s,r-q*s]}assert.equal(r,1n);return mod(t,M)}
function vp(x,p){if(!x)return Infinity;let i=0;while(x%p===0n){x/=p;i++}return i}
function bin(n,k){let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x}
const w=[[0,0,0,0,0],[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]];
function diffs(B,p,h){return Array.from({length:(p-1)*h},(_,i)=>B[i]-B[i%h+(p-1)*h])}
function grades(D,p){let l=D.length,C=Array.from({length:l},(_,i)=>D.slice(i).reduce((a,x,j)=>a+x*bin(i+j,i),0n));return [Math.min(...C.map((x,i)=>l*vp(x,p)+i)),C]}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a}
function mu(n){let sign=1;for(let p=2;p<=n;p++)if(n%p===0){n/=p;sign=-sign;if(n%p===0)return 0}return sign}
function ram(m,a){let g=gcd(a,m),z=0;for(let d=1;d<=g;d++)if(g%d===0)z+=d*mu(m/d);return BigInt(z)}
function det(a){let n=a.length,prev=1n,sgn=1n;for(let i=0;i<n-1;i++){let r=i;while(r<n&&!a[r][i])r++;if(r===n)return 0n;if(r!==i){[a[i],a[r]]=[a[r],a[i]];sgn=-sgn;}let x=a[i][i];for(let j=i+1;j<n;j++){for(let k=i+1;k<n;k++)a[j][k]=(a[j][k]*x-a[j][i]*a[i][k])/prev;a[j][i]=0n}prev=x}return sgn*a[n-1][n-1]}
for(let [pn,k,g,Y] of [[3,1,2,[1,1]],[3,2,2,[1,1]],[3,3,2,[1,1]],[7,1,3,[1,-1,1]],[7,2,3,[1,-1,1]],[11,1,2,[1,-1,1,-1,1]]]){
 const p=BigInt(pn),h=pn**(k-1),n=pn*h,l=(pn-1)*h,d=Y.length-1,M=p**BigInt(k+1),big=p**16n,u=p+1n;
 const tau=pow(BigInt(g),p**BigInt(k),M),tauBig=pow(BigInt(g),p**15n,big);assert.equal(pow(tau,BigInt(pn-1),M),1n);
 const W=Array.from({length:n},()=>Array(pn-1).fill(0)),Ns=Array(n).fill(0),seen=new Set();
 for(let a=0;a<n;a++)for(let j=0;j<pn-1;j++){const b=mod(pow(tau,BigInt(j),M)*pow(u,BigInt(a),M),M);const x=w[Number(M%5n)][Number(b%5n)];assert.ok(!seen.has(String(b)));seen.add(String(b));W[a][j]=x;Ns[a]+=Math.abs(x);C.cellMasses++}
 assert.equal(seen.size,(pn-1)*n);C.cellCoverage+=seen.size;
 function evalB(j){return W.map(a=>mod(a.reduce((s,x,i)=>s+BigInt(x)*pow(inv(tauBig,big),BigInt(i*j),big),0n),big))}
 const B=evalB(1),D=diffs(B,pn,h),[m,Coeff]=grades(D,p);
 for(let x of [0n,p,2n*p]){
  let v=1n+x,F=0n,group=0n;
  // Literal signed b-residue integrand at precision M; use independent a,j lookup to compute omega^-1.
  for(let a=0;a<n;a++)for(let j=0;j<pn-1;j++){let b=mod(pow(tau,BigInt(j),M)*pow(u,BigInt(a),M),M);let ww=BigInt(w[Number(M%5n)][Number(b%5n)]);F+=ww*pow(inv(tau,M),BigInt(j),M)*pow(inv(v,M),BigInt(a),M)}
  for(let a=0;a<n;a++)group+=B[a]*pow(inv(v,M),BigInt(a),M);assert.equal(mod(F,M),mod(group,M));C.substitutionChecks++;
  if(x===p){let direct=0n;for(let b=1n;b<M;b++)if(b%p)direct+=BigInt(w[Number(M%5n)][Number(b%5n)])*inv(b,M);assert.equal(mod(F,M),mod(direct,M));C.substitutionChecks++}
 }
 // Independent exact global norm as a tensor multiplication determinant.
 const E=Array.from({length:l},()=>Array(d).fill(0n));
 function ypow(j){let z=Array(j+1).fill(0n);z[j]=1n;for(let i=j;i>=d;i--)if(z[i])for(let r=0;r<d;r++)z[i-d+r]-=z[i]*BigInt(Y[r]);return Array.from({length:d},(_,i)=>z[i]||0n)}
 const yv=Array.from({length:pn-1},(_,j)=>ypow((pn-1-j)%(pn-1)));
 for(let a=0;a<l;a++)for(let j=0;j<pn-1;j++)for(let r=0;r<d;r++)E[a][r]+=BigInt(W[a][j]-W[a%h+(pn-1)*h][j])*yv[j][r];
 function Xmul(A){let Z=Array.from({length:l},(_,i)=>i===0?Array(d).fill(0n):A[i-1].slice());for(let i=0;i<l;i+=h)for(let j=0;j<d;j++)Z[i][j]-=A[l-1][j];return Z}
 function Ymul(A){return A.map(a=>Array.from({length:d},(_,j)=>(j===0?0n:a[j-1])-a[d-1]*BigInt(Y[j])))}
 const cols=[];let E1=E;for(let i=0;i<l;i++){let E2=E1;for(let j=0;j<d;j++){cols.push(E2.flat());E2=Ymul(E2)}E1=Xmul(E1)}
 const norm=det(Array.from({length:l*d},(_,i)=>cols.map(c=>c[i])));assert.ok(norm!==0n);let abs=norm<0n?-norm:norm;
 C.exactNorms++;let total=0;for(let j=1;j<pn-1;j++){let a=j,b=pn-1;while(b)[a,b]=[b,a%b];if(a!==1)continue;const [g]=grades(diffs(evalB(j),pn,h),p);assert.ok(Number.isFinite(g)&&g<16*l);total+=g;C.localNormValuations++}
 assert.equal(vp(norm,p),total);assert.ok(m<=total);const S=Ns.reduce((x,n)=>x+BigInt(n*n),0n);assert.ok(abs**2n*BigInt(l)**BigInt(l*d)<=(BigInt(n)*S)**BigInt(l*d));assert.ok(2*m<l*d*(k+2));C.sharpNormBounds++;
 let energy=0n;for(let a=0;a<h;a++)for(let j=0;j<pn;j++)for(let k=j+1;k<pn;k++)for(let t=0;t<pn-1;t++)for(let z=0;z<pn-1;z++)energy+=BigInt(h*(W[a+j*h][t]-W[a+k*h][t])*(W[a+j*h][z]-W[a+k*h][z]))*ram(pn-1,t-z);
 assert.ok(energy>0n);assert.ok(abs**2n*BigInt(l*d)**BigInt(l*d)<=energy**BigInt(l*d));assert.ok(energy<=BigInt(d*n)*S);C.exactPrimitiveEnergyBounds++;
 // Exact synthetic integral cylinder values force each threshold and boundary independently.
 for(let r=1;r<=k;r++)for(let strict of [false,true])for(let shift=0;shift<4;shift++){
  let B=Array.from({length:n},(_,a)=>BigInt((a%h+1)*(shift+2)-(a%h%3)));
  const power=p**BigInt(r);B[0]+=power*(strict?p:1n);if(l>1){B[1]+=2n*power;B[0]-=2n*power}
  const D=diffs(B,pn,h),[m,cc]=grades(D,p);assert.ok(D.every(x=>x%power===0n));assert.equal(m>r*l,strict);if(!strict)assert.equal(m,r*l);C.syntheticThresholds++;
  for(let x of [0n,p,2n*p]){let v=1n+x,Wmod=p**BigInt(r+1),F=B.reduce((s,a,i)=>s+a*pow(inv(v,Wmod),BigInt(i),Wmod),0n);let rhs=cc[0];for(let i=0;i<h;i++)rhs+=p*B[i+(pn-1)*h]*pow(inv(v,Wmod),BigInt(i),Wmod);assert.equal(mod(F,Wmod),mod(rhs,Wmod));C.syntheticSubstitutions++}
 }
 C.actualPanels++;
}
console.log(JSON.stringify(C));
