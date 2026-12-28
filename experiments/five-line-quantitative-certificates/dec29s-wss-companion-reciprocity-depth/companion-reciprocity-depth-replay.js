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
const C={profiles:0,depth2:0,repeated:0,bezout:0,fullReciprocity:0,unitReciprocity:0,depthEquation:0,lowD:0,highD:0,equalSmallN:0,equalSmallLambda:0,equalSquare:0,cancellation:0,ordinary:0,precision:0,homogeneous:0,companionPrecision:0,late:0,actualPanels:0,actualCells:0};
function scaledTop(g,a,H){return rem(mul(g,a),H)[H.length-2]}
function test(P,N,p,u,repeated=false){let W=omega(N),f=mul(P,u),S=data(P,W,p),X=data(W,P,p),F=data(f,W,p);if(!S||!X||!F||!S.e)return null;
 let e=S.e,r=S.r,l=P.length-1,M=pow(p,BigInt(e)),C0=F.a[N-r],U=mod(u[0],p),D=vp(evalp(f,p),p),n=1+vp(BigInt(N),p);assert(e===X.e&&e===F.e&&r===X.r&&r===F.r,"both inverse lengths");assert(JSON.stringify(S.diag.filter(x=>x))===JSON.stringify(X.diag.filter(x=>x))&&JSON.stringify(S.diag)===JSON.stringify(F.diag),"both complete Smith");
 assert(mod(F.a[N-r]*U,p)===S.a[N-r]&&mod(S.a[N-r]+X.a[l-r],p)===0n,"inverse leading reciprocity");assert(C0!==0n,"weighted scalar");C.profiles++;if(D>=2&&D<Infinity)C.depth2++;if(repeated)C.repeated++;
 // Exact rational monic Bezout identity using common denominator, no finite approximation.
 let zz=add(mul(P,S.coeff.map(x=>x*X.den)),mul(W,X.coeff.map(x=>x*S.den)));assert(zz[0]===M*S.den*X.den&&zz.slice(1).every(x=>x===0n),"Bezout rational identity");C.bezout++;
 // Full pairing reciprocity for arbitrary polynomial monomials, including degrees past Pω.
 let a=S.res(e),b=X.res(e),af=F.res(e),Y=yp(N-1);
 // U^-1 in X mod p^e, exact unit inverse on lattice.
 let ui=data(u,P,p);assert(ui.e===0,"analytic unit inverse");let Uinv=ui.res(e);
 for(let j=0;j<2*Math.min(l,N)+3;j++){let g=shift(Y,j);let z=scaledTop(g,a,W),w=scaledTop(g,b,P);assert(mod(z+w,M)===0n,"full companion/circulant reciprocity");C.fullReciprocity++;let wt=scaledTop(mul(g,Uinv),b,P);assert(mod(scaledTop(g,af,W)+wt,M)===0n,"analytic full reciprocity");C.unitReciprocity++}
 // Exact arbitrary-depth specialization; actual f-specific sign formula tested here synthetically.
 if(D>0&&D<Infinity){let G=mod(evalp(f,p)/pow(p,BigInt(D)),p),m=Math.min(D,n),br=(D<=n&&r===N?G:0n)-(n<=D&&r===l?U:0n);assert(e>=m&&mod(C0*br,p)===(e===m?1n:0n),"depth eq");C.depthEquation++;if(D<n)C.lowD++;else if(n<D)C.highD++;else if(N<l)C.equalSmallN++;else if(l<N)C.equalSmallLambda++;else{C.equalSquare++;if(r===N&&G===U){assert(e>n,"exact cancellation");C.cancellation++}}}
 let b1=vp(f[0],p);assert((r===N)===(e===b1),"ordinary homogeneous iff");if(r===N)assert(mod(C0* (f[0]/M),p)===1n,"ordinary normalized coeff");C.ordinary++;
 // actual bound p^e: nonhomogeneous leading unchanged, full SNF exact; homogeneous sign flip.
 if(r<N){let ff=add(f,Array.from({length:N},(_,j)=>M*BigInt(j%3-1)));let K=data(ff,W,p);assert(K&&JSON.stringify(K.diag)===JSON.stringify(F.diag)&&K.a[N-r]===C0,"one digit precision");C.precision++}else{let v=2n;while(v%p===0n||Array.from({length:Number(p)-1},(_,i)=>BigInt(i+1)).some(x=>x*x%p===v%p))v++;
 let ff=f.map(x=>x*v),K=data(ff,W,p);assert(K&&K.e===e&&K.r===r&&K.a[N-r]===mod(C0*inv(v,p),p)&&K.a[N-r]!==C0,"homogeneous precision obstruction");C.homogeneous++}
 if(r<l){let w=add(W,Array.from({length:l},(_,j)=>M*BigInt(j%3-1))),K=data(w,P,p);assert(K&&JSON.stringify(K.diag)===JSON.stringify(X.diag)&&K.a[l-r]===X.a[l-r],"companion precision");C.companionPrecision++}
 if(N>=l&&N<=9){let Wnext=omega(N*Number(p)),Z=data(Wnext,P,p);assert(Z.e===e+1&&Z.r===r&&Z.a.every((x,i)=>x===X.a[i])&&Z.diag.every((x,i)=>x===X.diag[i]+1),"late companion residue and Smith stable");C.late++}
 return {e,r}}
for(let p of [3n,7n,11n]){let polys=[[p,1n],[p*p,1n],[p*p,p,1n],[p*p,0n,1n],[p*p*p,0n,0n,1n],[p*p,p,0n,1n],[p,p,0n,1n],[p*p,0n,0n,0n,1n],[p*p,p*p,p,0n,1n]];
 let repeated=mul([p,1n],[p,1n]);polys.push(repeated);polys.push(mul(repeated,[p*p,1n]));polys.push(mul(repeated,repeated));
 for(let i=0;i<polys.length;i++)for(let N of (p===3n?[1,3,9]:[1,Number(p)]))test(polys[i],N,p,[2n,1n],i>=polys.length-3);
 for(let N of [1,Number(p)]){let n=1+vp(BigInt(N),p);for(let k of [n,n+1,n+2])for(let c of [1n,2n]){let P=omega(N);P[0]+=pow(p,BigInt(k))*c;test(P,N,p,[1n,1n])}}
 // worst-case one-digit sharpness: equal lower precision, different top exponents
 for(let k of [1,2,3]){let a=data([pow(p,BigInt(k)),1n],omega(Number(p)),p),b=data([pow(p,BigInt(k+1)),1n],omega(Number(p)),p);assert(a.e===k+1&&b.e===k+2&&a.r===1&&b.r===1,"sharp lower digit")}
}
// Actual fixed D=0 signed cells: verify finite f is unit and normalized Fibonacci residue at T=p.
const rows=[[0,0,0,0,0],[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]];
function modpow(a,e,m){let v=1n;while(e){if(e&1n)v=mod(v*a,m);a=mod(a*a,m);e>>=1n}return v}
function fib(n){let a=0n,b=1n;for(let j=0n;j<n;j++)[a,b]=[b,a+b];return a}
for(let p of [3n,7n,11n,13n])for(let n of [1,2]){let N=Number(pow(p,BigInt(n-1))),M=pow(p,BigInt(n)),K=pow(p,3n),f=Array(N).fill(0n);
 for(let a=1n;a<p;a++){let t=a;for(let i=1;i<Math.max(3,n);i++)t=modpow(t,p,K);let ti=inv(t,K);
 for(let j=0;j<N;j++){let b=mod(t*modpow(1n+p,BigInt((N-j)%N),M),M);f[j]=mod(f[j]+BigInt(rows[Number(M%5n)][Number(b%5n)])*ti,K);C.actualCells++}}
 let ft=[0n];for(let j=0;j<N;j++)ft=add(ft,yp(j).map(x=>x*f[j]));let A=data(ft,omega(N),p),chi=p%5n===1n||p%5n===4n?1n:-1n,q=p-chi,F=fib(q);assert(A.e===0&&F%p===0n&&F%(p*p)!==0n&&mod(evalp(ft,p),p)===mod(chi*F/p,p),"actual normalized D0");C.actualPanels++}
console.log(JSON.stringify(C));
