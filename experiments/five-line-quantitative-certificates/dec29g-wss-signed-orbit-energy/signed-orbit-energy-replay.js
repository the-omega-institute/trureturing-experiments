'use strict';
const assert=require('node:assert/strict');
const W=[[0,0,0,0,0],[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]];
let C={panels:0,unitCells:0,reflectionPairs:0,coarseRefinements:0,scaleIdentities:0,orbitEnergies:0,mobiusEnergyEqualities:0,evenOrbitZeros:0,powerTwoEqualities:0,ramanujanEnergyChecks:0,localGrades:0,strongNormBounds:0,closedBoundChecks:0,uniformCapChecks:0};
const pow=(a,n,M)=>{let r=1n;while(n){if(n%2n)r=r*a%M;n/=2n;a=a*a%M}return r};
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a}
function mu(n){let s=1;for(let p=2;p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0}return s}
function ram(m,a){const g=gcd(m,a);let r=0;for(let d=1;d<=g;d++)if(g%d===0)r+=d*mu(m/d);return BigInt(r)}
function vp(x,p){if(!x)return Infinity;let r=0;while(x%p===0n){x/=p;r++}return r}
const mod=(x,M)=>(x%M+M)%M;
function inv(a,M){let t=0n,n=1n,r=M,s=mod(a,M);while(s){let q=r/s;[t,n]=[n,t-q*n];[r,s]=[s,r-q*s]}assert.equal(r,1n);return mod(t,M)}
const T=M=>(2*M+([0,-2,-4,4,2][M%5]))/5;
for(const [pn,k,g] of [[3,1,2],[3,2,2],[3,3,2],[7,1,3],[7,2,3],[11,1,2],[11,2,2],[13,1,2],[13,2,2],[17,1,3]]){
 const p=BigInt(pn),q=pn-1,n=pn**k,h=n/pn,M=pn*n,l=q*h,d0=Array.from({length:q},(_,i)=>i).filter(i=>gcd(i,q)===1).length,D=l*d0,div=Array.from({length:q},(_,i)=>i+1).filter(i=>q%i===0);
 const chi=[0,1,-1,-1,1][pn%5],big=p**12n,tauBig=pow(BigInt(g),p**11n,big);
 function table(k){let n=pn**k,M=pn*n,MM=BigInt(M),tau=pow(BigInt(g),p**BigInt(k),MM),u=p+1n,seen=new Set();let a=1n,A=[];
  for(let j=0;j<n;j++){let b=a,arr=[];for(let t=0;t<q;t++){let x=Number(b);assert.ok(!seen.has(x));seen.add(x);arr.push(W[M%5][x%5]);assert.equal(W[M%5][(M-x)%5],-W[M%5][x%5]||0);C.reflectionPairs++;b=b*tau%MM}A.push(arr);a=a*u%MM}
  assert.equal(seen.size,q*n);C.unitCells+=seen.size;
  let N=0;for(let b=0;b<M;b++)if(W[M%5][b%5])N++;
  assert.equal(N,T(M));let unit=A.flat().reduce((x,w)=>x+w*w,0);assert.equal(unit,T(M)-T(M/pn));
  for(let b=0;b<M/pn;b++){assert.equal(W[M%5][pn*b%5],chi*W[(M/pn)%5][b%5]);C.scaleIdentities++}
  return {A,unit}
 }
 const {A,unit}=table(k),coarse=table(k-1);
 for(let a=0;a<h;a++)for(let t=0;t<q;t++){let z=0;for(let j=0;j<pn;j++)z+=A[a+j*h][t];assert.equal(z,coarse.A[a][t]);C.coarseRefinements++}
 function V(A,d){let qd=q/d,v=0n;for(let row of A)for(let t=0;t<qd;t++){let z=0n;for(let j=0;j<d;j++)z+=BigInt(row[t+j*qd]);v+=z*z}return v}
 let energy=0n,Sall=0n;
 for(let d of div){const v=V(A,d),v0=V(coarse.A,d),e=BigInt(q/d*h)*(BigInt(pn)*v-v0);assert.ok(e>=0n);if(d===1)Sall=e;if(d%2===0){assert.equal(v,0n);assert.equal(v0,0n);C.evenOrbitZeros++}energy+=BigInt(mu(d))*e;C.orbitEnergies++}
 assert.equal(Sall,BigInt(q*h*(pn*unit-coarse.unit)));assert.ok(energy>0n&&energy<=Sall&&energy%4n===0n);C.mobiusEnergyEqualities++;
 if((q&(q-1))===0){assert.equal(energy,Sall);C.powerTwoEqualities++}
 // Independent primitive Fourier energy using the full Ramanujan pair matrix.
 let R=0n;for(let a=0;a<h;a++)for(let j=0;j<pn;j++)for(let z=j+1;z<pn;z++)for(let t=0;t<q;t++)for(let v=0;v<q;v++)R+=BigInt(h*(A[a+j*h][t]-A[a+z*h][t])*(A[a+j*h][v]-A[a+z*h][v]))*ram(q,t-v);
 assert.equal(R,energy);C.ramanujanEnergyChecks++;
 // All chosen primitive tame local grades calculated from finite sibling values.
 const Bmat=Array.from({length:l},(_,i)=>{let b=1n;return Array.from({length:i+1},(_,j)=>{if(j===0)return 1n;b=b*BigInt(i-j+1)/BigInt(j);return b})});
 let msum=0;
 for(let t=1;t<q;t++)if(gcd(t,q)===1){const coeff=Array.from({length:q},(_,i)=>pow(inv(tauBig,big),BigInt(t*i),big));const B=A.map(row=>mod(row.reduce((x,w,j)=>x+BigInt(w)*coeff[j],0n),big));let m=Infinity;
  const D=B.slice(0,l).map((v,i)=>mod(v-B[i%h+(pn-1)*h],big));for(let i=0;i<l;i++){let v=0n;for(let j=i;j<l;j++)v+=D[j]*Bmat[j][i];m=Math.min(m,l*vp(mod(v,big),p)+i)}assert.ok(Number.isFinite(m)&&m<12*l);msum+=m;C.localGrades++}
 assert.ok(p**BigInt(2*msum)*(4n*BigInt(D))**BigInt(D)<=energy**BigInt(D));C.strongNormBounds++;
 assert.ok(p**BigInt(2*msum)*(4n*BigInt(d0))**BigInt(D)<=BigInt(pn*unit-coarse.unit)**BigInt(D));C.closedBoundChecks++;
 if(pn>=7){assert.ok(5n*BigInt(pn*unit-coarse.unit)<2n*p**BigInt(k+2));assert.ok(p**BigInt(2*msum)*BigInt(10*d0)**BigInt(D)<p**BigInt(D*(k+2)));assert.ok(4*msum<D*(2*k+3));if(10*d0>=pn)assert.ok(2*msum<D*(k+1));C.uniformCapChecks++}
 C.panels++;
}
console.log(JSON.stringify(C));
