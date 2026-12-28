"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const mod=(x,m)=>((x%m)+m)%m, pow=(a,n)=>{let z=1n;while(n){if(n&1n)z*=a;n>>=1n;if(n)a*=a}return z};
const vp=(x,p)=>{if(!x)return Infinity;let j=0;while(x%p===0n){x/=p;j++}return j};
const inv=(a,p)=>{a=mod(a,p);for(let j=1n;j<p;j++)if(a*j%p===1n)return j;throw Error("nonunit")};
const leg=(a,p)=>{a=mod(a,p);if(!a)return 0;for(let j=1n;j<p;j++)if(j*j%p===a)return 1;return -1};
const C={profiles:0,trace:0,twists:0,phase:0,weighted:0,orientation:0,shiftOrientation:0,precision:0,blind:0,actualPanels:0,actualCells:0,actualProjection:0,late:0,cyclotomicResidue:0,cyclotomicLate:0};
function det(A){A=A.map(x=>x.slice());const n=A.length;if(!n)return 1n;let sign=1n,prev=1n;for(let k=0;k<n-1;k++){if(!A[k][k]){let i=k+1;while(i<n&&!A[i][k])i++;if(i===n)return 0n;[A[k],A[i]]=[A[i],A[k]];sign=-sign}let q=A[k][k];for(let i=k+1;i<n;i++){for(let j=k+1;j<n;j++){let h=A[i][j]*q-A[i][k]*A[k][j];assert(h%prev===0n,"Bareiss exact");A[i][j]=h/prev}A[i][k]=0n}prev=q}return sign*A[n-1][n-1]}
function mult(a,b){let N=a.length,z=Array(N).fill(0n);for(let i=0;i<N;i++)for(let j=0;j<N;j++)z[(i+j)%N]+=a[i]*b[j];return z}
function cpow(a,k){let z=Array(a.length).fill(0n);z[0]=1n;for(let i=0;i<k;i++)z=mult(z,a);return z}
function cv(P,N){let t=Array(N).fill(0n);t[0]-=1n;t[1%N]+=1n;let z=Array(N).fill(0n);for(let j=0;j<P.length;j++){let v=cpow(t,j);for(let i=0;i<N;i++)z[i]+=P[j]*v[i]}return z}
function circ(a){let N=a.length;return Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>a[(i-j+N)%N]))}
function rank(A,p){A=A.map(x=>x.map(v=>mod(v,p)));let r=0;for(let j=0;j<A[0].length&&r<A.length;j++){let k=r;while(k<A.length&&!A[k][j])k++;if(k===A.length)continue;[A[r],A[k]]=[A[k],A[r]];let t=inv(A[r][j],p);for(let i=r+1;i<A.length;i++){let q=A[i][j]*t;for(let l=j;l<A[0].length;l++)A[i][l]=mod(A[i][l]-q*A[r][l],p)}r++}return r}
function analysis(F,p){let N=F.length,A=circ(F),D=det(A);if(!D)return null;let vD=vp(D,p),adj=[];for(let j=0;j<N;j++){let M=A.map((row,i)=>row.map((v,l)=>l===j?(i===0?1n:0n):v));adj.push(det(M))}
let e=Math.max(0,vD-Math.min(...adj.map(x=>vp(x,p)))),u=inv(D/pow(p,BigInt(vD)),p),g=adj.map(x=>{let w=vp(x,p)+e-vD;return w===0?mod(x/pow(p,BigInt(vD-e))*u,p):0n});let r=rank(circ(g),p);return {e,r,g,vD}}
const mulPoly=(a,b,P)=>{let l=P.length-1,z=Array(2*l-1).fill(0n);for(let i=0;i<l;i++)for(let j=0;j<l;j++)z[i+j]+=a[i]*b[j];for(let i=z.length-1;i>=l;i--)for(let j=0;j<l;j++)z[i-l+j]-=z[i]*P[j];return z.slice(0,l)};
function eig(P,N,p){let l=P.length-1,z=Array(l).fill(0n),g=z.slice();z[0]=1n;g[0]=1n;g[1]=1n;for(let i=0;i<N;i++)z=mulPoly(z,g,P);z[0]-=1n;let b=Math.min(...z.map((a,i)=>vp(a,p)*l+i)),j=b%l,k=(b-j)/l;
let rho=mod(-inv(P[0]/p,p),p),eta=mod(z[j]/pow(p,BigInt(k))*pow(rho,BigInt(k)),p);return {b,rho,eta}}
function histogram(p,c){let k=Number(p),H=Array(k).fill(0);for(let x=0n;x<p;x++)H[Number(mod(c*x*x*inv(2n,p),p))]++;return H}
function gcoeff(g,t,j,p){return mod(mult(g,cpow(t,j))[0],p)}
function test(P,N,p,eisen){let f=cv(P,N),A=analysis(f,p);if(!A||!A.e)return;C.profiles++;let {e,r,g,vD}=A,t=cv([0n,1n],N),s=gcoeff(g,t,r-1,p);assert(s,"nonzero weighted coefficient");for(let i=0;i<N;i++)assert(mod(mult(g,cpow(t,r-1))[i],p)===s,"rank one cyclic coeff");assert(gcoeff(g,t,r,p)===0n,"next kills");let ns=1n;while(leg(ns,p)!==-1)ns++;
for(let j=0;j<r;j++){let d=r-j,G=Array.from({length:d},(_,i)=>Array.from({length:d},(_,l)=>gcoeff(g,t,j+i+l,p)));for(let i=0;i<d;i++)for(let l=0;l<d;l++)if(i+l>=d-1)assert(G[i][l]===(i+l===d-1?s:0n),"anti diagonal");assert(mod(det(G),p)===mod((d*(d-1)/2%2?-1n:1n)*pow(s,BigInt(d)),p),"weighted determinant");C.weighted++}
let H=histogram(p,s),Hn=histogram(p,s*ns);assert(H.every((h,i)=>h+Hn[i]===2),"exact opposite phase using cyclotomic sum");C.phase++;
let twist=cv([ns,1n],N),Ft=mult(f,twist),B=analysis(Ft,p);assert(B.e===e&&B.r===r&&gcoeff(B.g,t,r-1,p)===mod(s*inv(ns,p),p),"nonsquare analytic twist");C.twists++;
let u=Array(N).fill(0n);u[1%N]=1n;for(let a=1;a<Number(p);a++){let x=cpow(u,a);x[0]-=1n;assert(gcoeff(g,x,r-1,p)===mod(s*pow(BigInt(a),BigInt(r-1)),p),"orientation");C.orientation++}
let yi=cpow(u,N-1);let ts=yi.map(x=>(1n+p)*x);ts[0]-=1n;assert(gcoeff(g,ts,r-1,p)===mod(s*((r-1)%2?-1n:1n),p),"affine shifted orientation on top block");C.shiftOrientation++;
let Fp=f.map((x,i)=>x+pow(p,BigInt(e+1))*BigInt((i%3)-1)),B2=analysis(Fp,p);assert(B2.e===e&&B2.r===r&&B2.g.every((x,i)=>x===g[i]),"precision inverse");C.precision++;
if(eisen){let E=eig(P,N,p);assert(E.b===vD&&e===Math.ceil(E.b/(P.length-1))&&r===E.b-(e-1)*(P.length-1),"eigen Smith");let ce=mod(-pow(E.rho,BigInt(e))*inv(E.eta,p),p);assert(ce===s,"trace leading residue");C.trace++;if(e>1&&r%2===0&&(P.length-1-r)%2===0)C.blind++}
return {e,r,s,b:vD};}
for(let p of [3n,7n,11n])for(let l of [2,3,4])for(let a of [1n,2n])for(let b of [0n,1n,2n]){let P=Array(l+1).fill(0n);P[0]=p*a;P[1]=p*b;P[l]=1n;let prev;for(let N of (p===3n?[1,3,9]:[1,Number(p)])){let v=test(P,N,p,true);if(v&&prev&&prev.b*(Number(p)-1)>l&&v.e===prev.e+1&&v.r===prev.r){assert(v.s===prev.s,"strict-crossing phase stable");C.late++}prev=v}}
for(let p of [3n,7n])for(let P of [[p*p,p,1n],[p*p,0n,0n,1n],[p*p,p*p,p,1n],[p,1n]])for(let N of [1,Number(p)])test(P,N,p,false);
// Actual fixed signed measure: direct Teich cylinder weights and precision coherence.
// These fixed small-prime panels are the D=0 control branch, not exceptional prime evidence.
const rows=[[0,0,0,0,0],[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]];
function modpow(a,e,m){let v=1n;while(e){if(e&1n)v=mod(v*a,m);a=mod(a*a,m);e>>=1n}return v}
function teich(a,p,k){let z=a;for(let i=1;i<k;i++){z=modpow(z,p,pow(p,BigInt(k)))}return z}
function signed(p,n,k){let N=Number(pow(p,BigInt(n-1))),M=pow(p,BigInt(n)),K=pow(p,BigInt(k)),f=Array(N).fill(0n),u=1n+p;
for(let a=1n;a<p;a++){let t=teich(a,p,Math.max(n,k)),ti=modpow(t,p-2n,K);for(let j=0;j<N;j++){let b=mod(t*modpow(u,BigInt((N-j)%N),M),M);assert(b>0&&b%p!==0n,"actual cell");f[j]=mod(f[j]+BigInt(rows[Number(M%5n)][Number(b%5n)])*ti,K);C.actualCells++}}return f}
for(let p of [3n,7n,11n,13n])for(let n of [1,2]){let a=signed(p,n,3),b=signed(p,n,4),M=p**3n;assert(a.every((x,i)=>x===mod(b[i],M)),"actual precision");let A=analysis(a,p);assert(A.e===0,"fixed nonexceptional control");C.actualPanels++;if(n===2){let z=signed(p,1,3)[0];assert(mod(a.reduce((x,y)=>x+y,0n),M)===z,"actual projection");C.actualProjection++}}

// Direct resonant cyclotomic coefficient readout, including actual-style nonsquare analytic unit twists.
function ppowY(i){let a=[1n];for(let j=0;j<i;j++){let b=Array(a.length+1).fill(0n);for(let l=0;l<a.length;l++){b[l]+=a[l];b[l+1]+=a[l]}a=b}return a}
for(let [p,h] of [[3n,1],[3n,3],[7n,1]]) {
 let N=Number(p)*h,l=N-h,Q=Array(l+1).fill(0n);
 for(let j=0;j<Number(p);j++){let a=ppowY(j*h);for(let i=0;i<a.length;i++)Q[i]+=a[i]}
 let ns=1n;while(leg(ns,p)!==-1)ns++;
 for(let j=0;j<l;j++)for(let k of [1,2,3]){let P=Q.slice();P[j]-=pow(p,BigInt(k))*(j===0&&k===1?2n:1n);assert(vp(P[0],p)===1,"resonant Eisenstein");
 let U=Array(l).fill(0n);U[0]=ns;U[1]=1n;
 let E=mulPoly(U,P.slice(0,l).map((a,i)=>a-Q[i]),Q);
 let m=Math.min(...E.map((a,i)=>l*vp(a,p)+i));assert(m===l*k+j,"resonant cyclotomic grade");
 let residue=mod(E[j]/pow(p,BigInt(k))*(k%2?-1n:1n),p);
 let Ft=mult(cv(P,N),cv([ns,1n],N)),A=analysis(Ft,p),T=cv([0n,1n],N);
 let rho=mod(-inv(P[0]/p,p),p),c=mod(pow(rho,BigInt(A.e-k))*(k%2?-1n:1n)*inv(residue,p),p);
 assert(A.vD===h+m&&c===gcoeff(A.g,T,A.r-1,p),"direct resonant cyclotomic readout");
 assert(A.e-k===(h+j<=l?1:2),"top exponent offset");
 if(m>l)assert(c===mod((A.e%2?-1n:1n)*inv(residue,p),p),"strict resonant c");
 C.cyclotomicResidue++;
 // Later stable coefficient independently from the eigenfield formula, avoiding a large dense matrix.
 let E2=eig(P,N*Number(p),p),e2=Math.ceil(E2.b/l),c2=mod(-pow(E2.rho,BigInt(e2))*inv(E2.eta,p)*inv(ns,p),p);
 assert(c2===c,"late cyclotomic phase");C.cyclotomicLate++;
 }
}

console.log(JSON.stringify(C));
