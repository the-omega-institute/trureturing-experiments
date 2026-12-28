"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)}, mod=(x,m)=>((x%m)+m)%m;
const pow=(a,n)=>{let z=1n;for(;n>0n;n>>=1n){if(n&1n)z*=a;if(n>1n)a*=a}return z};
const vp=(x,p)=>{if(!x)return Infinity;let j=0;while(x%p===0n){j++;x/=p}return j};
function inv(a,m){let r=m,s=mod(a,m),u=0n,v=1n;while(s){let q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v]}assert(r===1n,"inverse unit");return mod(u,m)}
function det(A){A=A.map(x=>x.slice());let n=A.length;if(!n)return 1n;let d=1n,sg=1n;for(let k=0;k<n-1;k++){if(!A[k][k]){let i=k+1;while(i<n&&!A[i][k])i++;if(i===n)return 0n;[A[k],A[i]]=[A[i],A[k]];sg=-sg}let t=A[k][k];for(let i=k+1;i<n;i++){for(let j=k+1;j<n;j++){let z=t*A[i][j]-A[i][k]*A[k][j];assert(z%d===0n,"Bareiss");A[i][j]=z/d}A[i][k]=0n}d=t}return sg*A[n-1][n-1]}
function mul(a,b){let z=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]+=a[i]*b[j];return z}
function add(a,b){let z=Array(Math.max(a.length,b.length)).fill(0n);for(let i=0;i<z.length;i++)z[i]=(a[i]||0n)+(b[i]||0n);return z}
function rem(a,H){let l=H.length-1,z=a.concat(Array(Math.max(0,l-a.length)).fill(0n));for(let i=z.length-1;i>=l;i--)for(let j=0;j<l;j++)z[i-l+j]-=z[i]*H[j];return z.slice(0,l)}
function yp(n){let a=[1n];for(let i=0;i<n;i++)a=mul(a,[1n,1n]);return a}
function omega(n){let a=yp(n);a[0]--;return a}
function evalp(a,x){let z=0n;for(let i=a.length-1;i>=0;i--)z=z*x+a[i];return z}
function shift(a,i){return Array(i).fill(0n).concat(a)}
function mat(f,H){let d=H.length-1,cols=Array.from({length:d},(_,i)=>rem(shift(f,i),H));return Array.from({length:d},(_,i)=>cols.map(col=>col[i]))}
function smith(A,p,k){let M=pow(p,BigInt(k)),n=A.length;A=A.map(row=>row.map(x=>mod(x,M)));let diag=[];for(let t=0;t<n;t++){let i0=-1,j0=-1,d=k;for(let i=t;i<n;i++)for(let j=t;j<n;j++){let g=vp(A[i][j],p);if(g<d){d=g;i0=i;j0=j}}if(i0<0){while(diag.length<n)diag.push(k);break}diag.push(d);[A[t],A[i0]]=[A[i0],A[t]];for(let i=0;i<n;i++)[A[i][t],A[i][j0]]=[A[i][j0],A[i][t]];let pd=pow(p,BigInt(d)),u=inv(A[t][t]/pd,M/pd);for(let i=t+1;i<n;i++){let q=mod(A[i][t]/pd*u,M/pd);for(let j=t;j<n;j++)A[i][j]=mod(A[i][j]-q*A[t][j],M);assert(A[i][t]===0n,"Smith pivot")}}return diag}
function data(f,H,p){let M=mat(f,H),D=det(M),n=M.length;if(!D)return null;let nums=[];for(let i=0;i<n;i++)nums.push(det(M.map((row,j)=>row.map((x,l)=>l===i?(j===0?1n:0n):x))));let v=vp(D,p),e=Math.max(0,v-Math.min(...nums.map(x=>vp(x,p)))),q=pow(p,BigInt(v-e));assert(nums.every(x=>x%q===0n),"integral top inverse");
 let den=D/pow(p,BigInt(v)),coeff=nums.map(x=>x/q),res=(k)=>{let m=pow(p,BigInt(k)),u=inv(den,m);return coeff.map(x=>mod(x*u,m))};
 let a=res(1),i=a.findIndex(x=>x!==0n);assert(i>=0,"top inverse nonzero");let r=n-i,diag=smith(M,p,e+1);assert(diag[n-1]===e&&diag.filter(x=>x===e).length===r,"Smith top multiplicity");
 return {e,r,diag,a,coeff,den,res}}

const C={profiles:0,depth2:0,repeated:0,arbitraryRepeatedH:0,smith:0,phase:0,steps:0,preparationDigits:0,scalarPrecision:0,terminalStall:0,nonhomogeneousLift:0,depthDefect:0,strictComparisons:0,ordinaryDefect:0,goldenDefect:0,positiveDeficit:0,actualPanels:0,actualCells:0,reverseModels:0,reverseStages:0,reverseUnits:0};
const minus=(a,b)=>add(a,b.map(x=>-x));
const coeffMod=(a,M)=>a.map(x=>mod(x,M));
const at=(a,i)=>a[i]||0n;
const pad=(a,n)=>Array.from({length:n},(_,i)=>at(a,i));
function prep(F,d,p,k,m){
 const M=pow(p,BigInt(k)),F0=pad(coeffMod(F,p),m+1),V0=F0.slice(d),V=V0.slice(),G=Array(d+1).fill(0n);G[d]=1n;
 assert(V0[0]!==0n&&F0.slice(0,d).every(x=>x===0n),"prep residue");
 for(let i=1;i<k;i++){
   const pi=pow(p,BigInt(i)),num=pad(minus(F,mul(G,V)),m+1);
   assert(num.every(x=>x%pi===0n),"Hensel divisible error");let E=num.map(x=>mod(x/pi,p)),B=Array(d).fill(0n);
   const inv0=inv(V0[0],p);for(let j=0;j<d;j++){let t=E[j];for(let l=1;l<=j;l++)t-=at(V0,l)*B[j-l];B[j]=mod(t*inv0,p)}
   const bv=mul(B,V0),A=pad(minus(E,bv),m+1).map(x=>mod(x,p));
   assert(A.slice(0,d).every(x=>x===0n),"Hensel divisible T");
   for(let j=0;j<d;j++)G[j]+=pi*B[j];for(let j=0;j<V.length;j++)V[j]+=pi*A[d+j];C.preparationDigits++;
 }
 assert(G[d]===1n&&G.slice(0,d).every(x=>x%p===0n)&&mod(V[0],p)===V0[0],"prepared monic unit");
 assert(pad(minus(F,mul(G,V)),m+1).every(x=>mod(x,M)===0n),"prepared product");return {G,V};
}
function staircase(H,g,p,K,track=false){
 let s=0,deg=H.length-1,exps=[],product=1n,J=[],S0=H.slice(),g0=g.slice();if(!deg)throw Error("degree zero divisor");
 for(let j=0;j<=S0.length;j++){
   let k=K-s;if(k<=0)return null;let M=pow(p,BigInt(k)),R=coeffMod(rem(g,H),M),a=Math.min(...R.map(x=>vp(x,p)));
   if(a===Infinity)return null;if(a>=k)return null;
   assert(j===0||a>=1,"later positive content");let F=R.map(x=>x/pow(p,BigInt(a))),d=F.findIndex(x=>x%p!==0n);assert(d>=0&&d<deg,"strict degree descent");
   let u=mod(F[d],p),G=d===0?[1n]:prep(F,d,p,k-a,deg-1).G;
   s+=a;for(let l=0;l<deg-d;l++)exps.push(s);product=mod(product*inv(u,p),p);
   J.push({H,g,G,a,d,k});
   if(d===0){let e=s,r=deg,c=mod(product*(j%2?-1n:1n),p);if(track)C.steps+=J.length;return {e,r,c,exps,J}}
   product=mod(product,p);g=H;H=G;deg=d;
 }
 throw Error("no termination");
}
function phaseRef(A,H,p){return A.a[H.length-1-A.r]}
function capval(g,t,p,k){let M=pow(p,BigInt(k)),x=mod(evalp(g,t),M);return x===0n?k:vp(x,p)}
function depths(A,H0,g0,p,t){let mm=Math.min(vp(evalp(H0,t),p),vp(evalp(g0,t),p));assert(mm<=A.e,"finite original specialization");
 let total=0,strict=0;
 for(let j=0;j<A.J.length;j++){let {H,g,G,a,k}=A.J[j],cap=k-a;let x=capval(g,t,p,cap),y=capval(H,t,p,cap),z=capval(G,t,p,cap);
  let m=Math.min(x,y),mnext=Math.min(y,z),d=a+mnext-m;assert(m===Math.min(y,a+z),"specialization min identity");assert(d===Math.min(a,Math.max(0,a+z-y))&&d>=0&&d<=a,"defect clamp");
  if(j>0){assert((d>0)===(x>y),"strict comparison");C.strictComparisons++;if(x>y)strict++}
  total+=d;C.depthDefect++;
 }
 assert(total===A.e-mm&&total>=strict,"telescoping deficit");if(total>0)C.positiveDeficit++;if(t===0n)C.ordinaryDefect++;if(t===p)C.goldenDefect++;
}
function test(H,g,p,repeated=false,repH=false){let A=data(g,H,p);if(!A||!A.e)return;let e=A.e,r=A.r,c=phaseRef(A,H,p),N=H.length-1;
 let B=staircase(H,g,p,2*e+12,true);assert(B&&JSON.stringify(B.exps)===JSON.stringify(A.diag)&&B.e===e&&B.r===r,"scalar Smith");assert(B.c===c,"scalar residue product");C.profiles++;C.smith++;C.phase++;if(repeated)C.repeated++;if(repH)C.arbitraryRepeatedH++;
 const D=vp(evalp(g,p),p);if(D>=2&&D<Infinity)C.depth2++;
 let L=staircase(H,g,p,e+1);assert(L&&L.c===c&&JSON.stringify(L.exps)===JSON.stringify(A.diag),"finite precision e+1");C.scalarPrecision++;
 assert(staircase(H,g,p,e)===null,"plain terminal digit stall");C.terminalStall++;
 if(r<N){let lift=coeffMod(rem(g,H),pow(p,BigInt(e)));let X=data(lift,H,p);assert(X&&X.e===e&&X.r===r,"arbitrary exact lift");let Y=staircase(H,lift,p,e+1);assert(Y&&Y.c===c&&JSON.stringify(Y.exps)===JSON.stringify(A.diag),"nonhomogeneous actual precision lift");C.nonhomogeneousLift++}
 for(let t of [0n,p,-p,2n*p])depths(B,H,g,p,t);
}
for(let p of [3n,7n,11n]){
 let polys=[[p,1n],[p*p,1n],[p*p,p,1n],[p*p,0n,1n],[p*p*p,0n,0n,1n],[p*p,p,0n,1n],[p,p,0n,1n],[p*p,0n,0n,0n,1n],[p*p,p*p,p,0n,1n]];
 let repeat=mul([p,1n],[p,1n]);polys.push(repeat);polys.push(mul(repeat,[p*p,1n]));polys.push(mul(repeat,repeat));
 for(let i=0;i<polys.length;i++)for(let N of (p===3n?[1,3,9]:[1,Number(p)]))test(omega(N),mul(polys[i],[2n,1n]),p,i>=polys.length-3);
 for(let N of [1,Number(p)])for(let k of [1,2,3]){let P=omega(N);P[0]+=pow(p,BigInt(k));test(omega(N),mul(P,[1n,1n]),p);}
 // Additional noncyclotomic tests with repeated monic divisor and/or multiplier.
 for(let k of [2,3,4]){let h=[1n],g=[1n];for(let j=0;j<k;j++){h=mul(h,[p,1n]);g=mul(g,[2n*p,1n])}test(h,mul(g,[2n,1n]),p,true,true)}
}

// Sharp abstract converse: reverse construct prescribed staircase, verify both exact scalar and baseline matrix.
for(let p of [3n,7n])for(let len of [1,2,3,4,5,6])for(let t of [0,1]){
 let D=Array.from({length:len},(_,j)=>len-j+1);D.push(0);let a=Array.from({length:len},(_,j)=>j===0?t:1+(j%2));
 if(len===1)a[0]=t+1;
 let u=Array.from({length:len},(_,j)=>BigInt(1+(j+t)%(Number(p)-1)));
 let H=Array(len+1);H[len]=[1n];H[len-1]=Array(D[len-1]+1).fill(0n);H[len-1][0]=p;H[len-1][D[len-1]]=1n;
 for(let j=len-1;j>=1;j--)H[j-1]=add(shift(H[j],D[j-1]-D[j]),H[j+1].map(x=>x*pow(p,BigInt(a[j]))*u[j]));
 let g=H[1].map(x=>x*pow(p,BigInt(a[0]))*u[0]),e=a.reduce((x,y)=>x+y,0);
 let A=staircase(H[0],g,p,e+1),B=data(g,H[0],p);assert(A&&B&&A.e===e&&A.r===D[len-1]&&A.J.length===len,"prescribed reverse degrees");
 let exps=[],sum=0,sign=1n;for(let j=0;j<len;j++){sum+=a[j];for(let l=0;l<D[j]-D[j+1];l++)exps.push(sum);sign=mod(sign*inv(u[j],p),p);assert(A.J[j].a===a[j]&&A.J[j].d===D[j+1],"exact prescribed step");let R=rem(A.J[j].g,A.J[j].H);assert(mod(R[D[j+1]]/pow(p,BigInt(a[j])),p)===u[j],"exact prescribed leading unit");C.reverseUnits++}
 sign=mod(sign*(len%2===0?-1n:1n),p);
 assert(JSON.stringify(exps)===JSON.stringify(B.diag)&&A.c===sign&&phaseRef(B,H[0],p)===sign,"reverse Smith and sign");
 C.reverseModels++;C.reverseStages+=len;
}

// Actual fixed nonexceptional signed f input; exact scalar unit terminal and normalized Fibonacci.
const rows=[[0,0,0,0,0],[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]];
function modpow(a,e,m){let v=1n;while(e){if(e&1n)v=mod(v*a,m);a=mod(a*a,m);e>>=1n}return v}
function fib(n){let a=0n,b=1n;for(let j=0n;j<n;j++)[a,b]=[b,a+b];return a}
for(let p of [3n,7n,11n,13n])for(let n of [1,2]){let N=Number(pow(p,BigInt(n-1))),M=pow(p,BigInt(n)),K=pow(p,3n),f=Array(N).fill(0n);
 for(let a=1n;a<p;a++){let t=a;for(let i=1;i<Math.max(3,n);i++)t=modpow(t,p,K);let ti=inv(t,K);
 for(let j=0;j<N;j++){let b=mod(t*modpow(1n+p,BigInt((N-j)%N),M),M);f[j]=mod(f[j]+BigInt(rows[Number(M%5n)][Number(b%5n)])*ti,K);C.actualCells++}}
 let ft=[0n];for(let j=0;j<N;j++)ft=add(ft,yp(j).map(x=>x*f[j]));let B=staircase(omega(N),ft,p,1),chi=p%5n===1n||p%5n===4n?1n:-1n,q=p-chi,F=fib(q);assert(B&&B.e===0&&B.J.length===1&&B.exps.every(x=>x===0)&&F%p===0n&&F%(p*p)!==0n&&mod(evalp(ft,p),p)===mod(chi*F/p,p),"actual D0 scalar unit");C.actualPanels++}
console.log(JSON.stringify(C));
