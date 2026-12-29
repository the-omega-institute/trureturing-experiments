"use strict";
const A=(x,m)=>{if(!x)throw Error(m)},mod=(x,m)=>((x%m)+m)%m;
function pow(a,n){let z=1n;while(n){if(n&1n)z*=a;n>>=1n;if(n)a*=a}return z}
function vp(x,p){if(!x)return Infinity;let n=0;while(x%p===0n){x/=p;n++}return n}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a}
function rat(a,b=1){if(b<0){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]}
const cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],eq=(a,b)=>cmp(a,b)===0;
function bc(n,k){if(k>n)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a}
function add(a,b){return Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n))}
function mul(a,b){let z=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]+=a[i]*b[j];return z}
function yp(n){return Array.from({length:n+1},(_,i)=>bc(n,i))}
function rem(a,P){let l=P.length-1,z=a.concat(Array(Math.max(0,l-a.length)).fill(0n));for(let i=z.length-1;i>=l;i--)for(let j=0;j<l;j++)z[i-l+j]-=z[i]*P[j];return z.slice(0,l)}
function Qpoly(pn,s){let h=pn**s,Q=[0n];for(let i=0;i<pn;i++)Q=add(Q,yp(i*h));return Q}
function leading(a,p,l,rho=-1n){let v=Infinity,idx=-1;for(let i=0;i<a.length;i++){let g=l*vp(a[i],p)+i;if(g<v){v=g;idx=i}}if(!Number.isFinite(v))return {v,idx,c:0n};let k=vp(a[idx],p),c=mod(a[idx]/p**BigInt(k)*(k%2?rho:1n),p);return {v,idx,c}}
function hasse(P,i){return P.slice(i).map((x,j)=>x*bc(i+j,i))}
function heights(P,p){let l=P.length-1,V=[Infinity];for(let i=1;i<=l;i++)V.push(leading(hasse(P,i),p,l).v);return V}
function polygon(V){let hull=[];for(let i=1;i<V.length;i++){if(!Number.isFinite(V[i]))continue;while(hull.length>=2){let a=hull[hull.length-2],b=hull[hull.length-1];if((V[b]-V[a])*(i-b)>=(V[i]-V[b])*(b-a))hull.pop();else break}hull.push(i)}
 let roots=[];for(let k=1;k<hull.length;k++){let i=hull[k-1],j=hull[k],d=rat(V[i]-V[j],j-i);for(let a=i;a<j;a++)roots.push(d)}return roots}
function contact(p,s,m){let h=p**s,l=(p-1)*h;for(let j=0;j<s;j++)if(m<=(j+2)*l&&m>=(j+1)*l){let d=p**(s-j);return rat(p**j*d+m-(j+1)*l,d)}return rat(m-((s+1)*l-h))}

const C={globalProfiles:0,highCyclic:0,tieNoncancel:0,tieCancel:0,maxExcessCyclic:0,smallExcessNonGalois:0,winnerBelow:0,directMomentGroup:0,relativeNormModels:0,relativeHasse:0,outerSign:0,kummerOrder:0,residueDegree:0,groupBreak:0,actualD0:0,actualCells:0,boundaryRealization:0,boundaryMax:0,boundarySmall:0,boundaryNoncancel:0,boundaryFullReadout:0,boundaryUnitDigits:0};
function ord(c,p){c=mod(c,p);A(c!==0n,"unit order");let v=1n;for(let i=1;i<Number(p);i++){v=mod(v*c,p);if(v===1n)return i}throw Error("order")}
function inv(a,p){for(let i=1n;i<p;i++)if(mod(a*i,p)===1n)return i;throw Error("inverse")}
function lcm(a,b){return a/gcd(a,b)*b}
function classify(delta,c,p){
 let q=Number(p)-1,ordc=ord(c,p),et=q/gcd(q,delta),D=lcm(et,ordc),ft=ordc/gcd(et,ordc);
 let brute=0;for(let k=1;k<=q;k++)if(k*delta%q===0&&k%ordc===0){brute=k;break}
 A(brute===D&&et*ft===D&&q%D===0,"Kummer class order");C.kummerOrder++;
 let g0=gcd(q,delta),f=0;for(let j=1;j<=q;j++){if((p**BigInt(j)-1n)/BigInt(g0)%BigInt(ordc)===0n){f=j;break}}
 A(f===ft,"finite field residue radical degree");C.residueDegree++;
 let lo=et*(delta-q)/q;A(Number.isInteger(lo)&&lo>0&&et*delta+et-1===Number(p)*et-1+lo*q,"Hilbert different break");C.groupBreak++;
 return {D,et,ft,lo};
}
function global(P,Q,pn,s,model=false){
 let p=BigInt(pn),h=pn**s,l=(pn-1)*h,q=pn-1,dc=(s+1)*l-h,outer=s*l-h,diff=Q.map((x,i)=>x-P[i]),M=leading(diff,p,l);
 if(!Number.isFinite(M.v)||M.v<=s*l||M.v<=l)return null;
 A(s>=1&&vp(P[0],p)===1&&mod(P[0]/p,p)===1n,"last branch Eisenstein");
 let m=M.v,j=M.idx,k=(m-j)/l,L=leading(hasse(P,1),p,l),delta=L.v-outer,c=mod((s%2?1n:-1n)*L.c,p),Ck=classify(delta,c,p);
 A(delta<=l+q,"uniform different excess");let derDiff=leading(hasse(diff,1),p,l);C.globalProfiles++;
 if(derDiff.v>dc){A(delta===l&&c===1n&&Ck.D===1,"high derivative cyclic");C.highCyclic++}
 if(derDiff.v===dc){let i=l-h+1,kap=mod(diff[i]/p**BigInt(s),p);if(kap!==p-1n){A(delta===l&&c===mod(1n+kap,p)&&Ck.et===1&&Ck.ft===ord(c,p)&&Ck.D>1,"tie no cancel unramified");C.tieNoncancel++}
 else{A(delta>l,"tie cancellation");C.tieCancel++}}
 if(delta>l){let r=delta-l;A(r<=q,"excess ceiling");if(r===q){A(c===1n&&Ck.D===1,"maximal excess cyclic");C.maxExcessCyclic++}else{A(Ck.et>1&&Ck.D>1,"small excess nongalois");C.smallExcessNonGalois++}}
 if(j>0&&j%pn!==0&&m-1<dc){let U=2n,E=rem(mul(P,[U,1n]),Q),Ej=mod(E[j]/p**BigInt(k),p);A(leading(E,p,l).v===m&&delta===m-1-outer,"direct lower moment grade");let cc=mod(((s+k+1)%2?-1n:1n)*BigInt(j)*Ej*inv(U,p),p);
 A(cc===c&&Ck.et===q/gcd(q,m),"direct lower residue group coordinate");C.winnerBelow++}
 if(m===dc+1&&delta===l){let U=2n,E=rem(mul(P,[U,1n]),Q),Ej=mod(E[j]/p**BigInt(s),p);A(c===mod(1n-Ej*inv(U,p),p)&&Ck.D===ord(c,p)&&Ck.et===1,"actual-style derivative boundary class");C.directMomentGroup++}

// Full actual-style finite layer boundary readout, including every cancellation excess.
 if(m===dc+1){
  let j0=l-h+1;A(j===j0&&k===s,"boundary winner");
  let U=Array(q+3).fill(0n).map((_,i)=>BigInt(i%3+1));U[0]=2n;
  let f=mul(U,P),E=rem(f,Q),W=add(yp(pn*h),[-1n]),F=rem(f,W);
  let Uobs=Array.from({length:q},(_,i)=>mod(F[l+i]||0n,p));
  let vinv=Array(q).fill(0n);vinv[0]=inv(Uobs[0],p);for(let i=1;i<q;i++){let z=0n;for(let a=1;a<=i;a++)z+=Uobs[a]*vinv[i-a];vinv[i]=mod(-vinv[0]*z,p)}
  let ps=p**BigInt(s);A(E.every(x=>x%ps===0n),"E normalized integral");let En=E.map(x=>mod(x/ps,p));A(En.slice(0,j0).every(x=>x===0n),"E initial truncated order");
  let first=-1,lead=0n;
  for(let r=0;r<q;r++){let i=j0+r;A(i<l&&i%pn!==0&&Q[i]%ps===0n&&P[i]%ps===0n,"boundary window");
   let z=Q[i]/ps;for(let a=0;a<=r;a++)z+=vinv[a]*En[i-a];z=mod(z,p);
   A(z===mod(P[i]/ps,p),"full triangular finite signed-style coefficient");if(first<0&&z){first=r;lead=z}C.boundaryUnitDigits++}
  let predDelta=first<0?l+q:l+first,predC=first<0?1n:mod(-BigInt(j0+first)*lead,p);
  A(delta===predDelta&&c===predC,"complete boundary closure readout");C.boundaryFullReadout++;
 }

 return {delta,c,globalDifferent:L.v,m,Ck};
}
for(let [pn,s] of [[3,1],[3,2],[3,3],[7,1],[11,1]]){let p=BigInt(pn),Q=Qpoly(pn,s),l=Q.length-1,h=pn**s;
 for(let k=1;k<=s+3;k++)for(let j=0;j<l;j++)for(let c of [-1n,1n,2n]){if(j===0&&k===1)continue;let P=Q.slice();P[j]-=p**BigInt(k)*c;global(P,Q,pn,s)}
 let win=l-h+1;for(let i=1;i<l;i++){if(i===win)continue;for(let k of [s,s+1]){let P=Q.slice();P[win]+=p**BigInt(s);P[i]-=p**BigInt(k);global(P,Q,pn,s)}}
}
// Independent direct relative polynomial construction over the lower cyclotomic ring.
// Polynomial coefficient ring O_K=Z[π] with π=ζ_{p^s}−1. Multiply in the exact monic cyclotomic power basis.
function ringMul(a,b,H){return rem(mul(a,b),H)}
function ringAdd(a,b,H){return rem(add(a,b),H)}
function ringPow(a,n,H){let z=rem([1n],H);while(n){if(n&1)z=ringMul(z,a,H);n>>=1;if(n)a=ringMul(a,a,H)}return z}
function ringCompose(a,b,H){let z=rem([0n],H);for(let i=a.length-1;i>=0;i--)z=ringAdd(ringMul(z,b,H),[a[i]],H);return z}
function polyRingMul(a,b,H0){let z=Array.from({length:a.length+b.length-1},()=>rem([0n],H0));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]=ringAdd(z[i+j],ringMul(a[i],b[j],H0),H0);return z}
function relativeNorm(g,pn,s,H0){let h=pn**s,z=[rem([1n],H0)];
 for(let a=1;a<h;a++)if(a%pn){let r=rem(add(yp(a),[-1n]),H0),v=g.map(x=>ringCompose(x,r,H0));z=polyRingMul(z,v,H0)}
 A(z.every(x=>x.slice(1).every(y=>y===0n)),"exact rational norm polynomial");return z.map(x=>x[0])}
function relativeDirect(g,pn,s,H0){
 let p=BigInt(pn),dk=H0.length-1,l=pn*dk,q=pn-1,delta=Infinity,c=0n;
 // π_K/β^p=residue1 from constant -π and all other contributions strictly higher.
 for(let j=1;j<=pn;j++){let z=leading(g[j].map(x=>x*BigInt(j)),p,dk);let w=pn*z.v+j-1;if(w<delta){delta=w;c=mod(-z.c,p)}}
 for(let i=2;i<pn;i++){let v=Infinity;for(let j=i;j<=pn;j++){let t=leading(g[j].map(x=>x*bc(j,i)),p,dk);v=Math.min(v,pn*t.v+j-i)}A(v*q>(pn-i)*delta,"relative Hasse strict");C.relativeHasse++}
 return {delta,c};
}
for(let [pn,s] of [[3,1],[3,2],[7,1]]){let p=BigInt(pn),Q=Qpoly(pn,s),H0=Qpoly(pn,s-1),d0=H0.length-1;
 for(let k=1;k<=s*2+3;k++)for(let i=0;i<pn;i++)for(let u of [-1n,1n,2n]){
  if(k===1&&i===0)continue; // ensure constant -π leading.
  let g=Array.from({length:pn+1},(_,j)=>rem([bc(pn,j)],H0));g[0]=rem([0n,-1n],H0);
  let term=Array(k+1).fill(0n);term[k]=u;g[i]=ringAdd(g[i],term,H0);
  let P=relativeNorm(g,pn,s,H0);A(P.length===pn*d0+1&&P[P.length-1]===1n,"global degree");
  let B=global(P,Q,pn,s,true);if(!B)continue;
  let local=relativeDirect(g,pn,s,H0);A(local.delta===B.delta&&local.c===B.c,"independent exact outer leading residue and relative different");
  C.relativeNormModels++;C.outerSign++;
 }
}

// Prescribed sharp relative models at the exact global derivative boundary.
for(let [pn,s] of [[3,1],[3,2],[7,1],[11,1]]){
 let p=BigInt(pn),Q=Qpoly(pn,s),H0=Qpoly(pn,s-1),h=pn**s,l=Q.length-1,q=pn-1,dc=(s+1)*l-h;
 for(let i=1;i<=pn;i++)for(let eta=1;eta<pn;eta++){
  if((i===1&&eta===1)||(i===pn&&eta!==1))continue;
  let g=Array.from({length:pn+1},()=>rem([0n],H0));g[0]=rem([0n,-1n],H0);g[pn]=rem([1n],H0);if(i<pn)g[i]=rem([p*BigInt(eta)],H0);
  let P=relativeNorm(g,pn,s,H0),B=global(P,Q,pn,s,true);A(B&&B.m===dc+1,"sharp relative boundary contact");
  let local=relativeDirect(g,pn,s,H0);A(local.delta===B.delta&&local.c===B.c,"sharp relative direct");
  let expectedDelta=i===pn?l+q:l+i-1,expectedC=i===pn?1n:mod(BigInt(i*eta),p);
  A(B.delta===expectedDelta&&B.c===expectedC,"all sharp residues/excess");
  if(i===pn){A(B.Ck.D===1,"maximal excess cyclic model");C.boundaryMax++}else if(i===1){A(B.Ck.et===1&&B.Ck.D>1,"noncancel unramified model");C.boundaryNoncancel++}else{A(B.Ck.et>1,"small excess nonGalois model");C.boundarySmall++}
  C.boundaryRealization++;
 }
}

// Fixed actual D0 golden signed primitive values, no conditional D1 claim.
const rows=[[0,0,0,0,0],[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]];
function mp(a,e,m){let z=1n;while(e){if(e&1n)z=mod(z*a,m);a=mod(a*a,m);e>>=1n}return z}
function fib(n){let a=0n,b=1n;for(let i=0n;i<n;i++)[a,b]=[b,a+b];return a}
for(let pn of [3,7,11,13,17]){let p=BigInt(pn),N=pn,M=p*p,K=p**3n,f=Array(N).fill(0n),Q=Qpoly(pn,0),l=Q.length-1;
 for(let a=1n;a<p;a++){let t=mp(mp(a,p,K),p,K),ti=mp(t,p-2n,K);for(let j=0;j<N;j++){let b=mod(t*mp(1n+p,BigInt((N-j)%N),M),M);f[j]=mod(f[j]+BigInt(rows[Number(M%5n)][Number(b%5n)])*ti,K);C.actualCells++}}
 let F=[0n];for(let j=0;j<N;j++)F=add(F,yp(j).map(x=>x*f[j]));let E=rem(F,Q),G=leading(E,p,l),chi=pn%5===1||pn%5===4?1n:-1n,C0=fib(p-chi);A(C0%p===0n&&C0%(p*p)!==0n&&G.v===0&&mod(E[0],p)===mod(chi*C0/p,p),"actual D0");C.actualD0++}
console.log(JSON.stringify(C));
