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
const C={profiles:0,strict:0,between:0,boundary:0,high:0,polygon:0,outerCounts:0,residualShell:0,derivative:0,derivativeTie:0,cancellation:0,directMomentTie:0,exactFromWinning:0,highDifferent:0,topBoundary:0,lastCluster:0,nonGaloisObstruction:0,actualD0:0,actualCells:0};
function test(pn,s,P,Q){
 let p=BigInt(pn),h=pn**s,l=(pn-1)*h,dc=(s+1)*l-h,D=Q.map((x,i)=>x-P[i]);A(P[l]===1n&&vp(P[0],p)===1&&P.slice(0,l).every(x=>vp(x,p)>=1),"Eisenstein");
 let M=leading(D,p,l);if(M.v===Infinity||M.v<=l)return;let m=M.v,j=M.idx,k=(m-j)/l,t=contact(pn,s,m);
 A(mod(P[0]/p,p)===1n&&cmp(t,rat(1))>0,"strict tie");
 let V=heights(P,p),R=polygon(V),q0=l,outer=0;A(R.length===l-1,"root count");
 for(let r=0;r<=s;r++){let g=pn**r,c=r===0?(pn-2)*h:(pn-1)*pn**(s-r);if(cmp(rat(g),t)<0){let count=R.filter(x=>eq(x,rat(g))).length;A(count===c,"outer root grade count");q0-=c;outer+=c*g;C.outerCounts++}}
 let atT=R.filter(x=>eq(x,t)).length,overT=R.filter(x=>cmp(x,t)>0).length,boundary=-1;for(let r=1;r<=s;r++)if(eq(t,rat(pn**r)))boundary=r;
 A(R.filter(x=>cmp(x,t)<0).length===l-q0,"outer cluster size");
 if(cmp(t,rat(h))>0)C.high++;else if(boundary>=0)C.boundary++;else C.between++;
 let expectedIndices=[q0];
 if(boundary<0){A(atT===0&&overT===q0-1,"between shell all closer");}
 else {A(atT===(pn-1)*q0/pn&&overT===q0/pn-1,"boundary shell multiplicity");expectedIndices.push(q0/pn)}
 let minima=[];for(let i=1;i<=l;i++){let v=V[i]*t[1]+i*t[0];A(v>=m*t[1],"shell no below");if(v===m*t[1])minima.push(i)}
 A(JSON.stringify(minima.sort((a,b)=>a-b))===JSON.stringify(expectedIndices.sort((a,b)=>a-b)),"shell residual exact monomial support");
 C.residualShell++;C.polygon++;
 let derQ=leading(hasse(Q,1),p,l),derP=leading(hasse(P,1),p,l),derDiff=leading(hasse(D,1),p,l);
 A(derQ.v===dc&&derQ.c===mod(s%2?1n:-1n,p),"Q prime normalized residue");A(derP.v===V[1],"different grade");
 if(derDiff.v!==dc)A(derP.v===Math.min(dc,derDiff.v),"different non-tie");
 else{C.derivativeTie++;let i=l-h+1,kap=mod(D[i]/p**BigInt(s),p);A(s>=1&&derDiff.idx===i-1&&vp(D[i],p)===s,"tie unique index");
 let c=mod((s%2?-1n:1n)*(-1n-kap),p);if(c){A(derP.v===dc&&derP.c===c,"different tie noncancel")}else{A(derP.v>dc&&derP.v<=dc+h-1,"different tie cancel");C.cancellation++}}
 if(j>0&&j%pn!==0){A(derDiff.v===m-1,"prime-to-p winner exact derivative");if(m-1!==dc){A(derP.v===Math.min(dc,m-1),"different from winning");C.exactFromWinning++}}
 if(m-1>dc){A(derP.v===dc,"high different equality");C.highDifferent++}
 if(m===dc+1&&s>=1){let u0=2n,E=rem(mul(P,[u0,1n]),Q),W=leading(E,p,l);
 A(W.v===m&&W.idx===j,"finite signed-style winner");let e=mod(E[j]/p**BigInt(s),p),kap=mod(D[j]/p**BigInt(s),p);
 A(e===mod(-u0*kap,p)&&(derP.v>dc)===(e===mod(u0,p)),"finite moment cancellation residue");let cP=mod(u0*inv(e,p),p);A((derP.v>dc)===(cP===1n),"exact weighted coefficient cross-link");C.directMomentTie++}
 if(s>=1&&eq(t,rat(h))){A(derP.v===dc&&R.filter(x=>eq(x,rat(h))).length===pn-1,"top boundary same full polygon");C.topBoundary++}
 if(s>=1&&cmp(t,rat(pn**(s-1)))>0&&cmp(t,rat(h))<0){let inner=R.filter(x=>cmp(x,t)>=0);A(inner.length===pn-1&&inner.every(x=>eq(x,inner[0])),"prime cluster constant distance");
 let z=rat(derP.v-s*l+h,pn-1);A(eq(z,inner[0]),"relative different mean");
 if(derP.v===dc)A(eq(z,rat(h)),"relative polygon equality");
 if(j>0&&j%pn!==0&&m-1<dc){A(eq(z,rat(m-1-s*l+h,pn-1)),"relative formula");if(m%(pn-1)!==0){A(z[1]>1,"nonGalois grade obstruction");C.nonGaloisObstruction++}}
 C.lastCluster++}
 C.derivative++;C.profiles++;C.strict++;
}
for(let [p,s] of [[3,0],[3,1],[3,2],[3,3],[7,0],[7,1],[11,0]]){
 let pB=BigInt(p),Q=Qpoly(p,s),l=Q.length-1,h=p**s;
 for(let k=1;k<=s+3;k++)for(let j=0;j<l;j++)for(let c of [-1n,1n,2n]){
  if(k===1&&j===0)continue;let P=Q.slice();P[j]-=pB**BigInt(k)*c;test(p,s,P,Q);
 }
 // Multi-coefficient perturbations with derivative tie even when the first winner is earlier.
 if(s>=1){let i=l-h+1;for(let j of [0,p,Math.min(l-1,2*p),Math.max(1,i-1)])for(let k of [1,s,s+1])for(let c of [-1n,1n]){
  if(j===i||j>=l||(j===0&&k===1))continue;let P=Q.slice();P[j]-=pB**BigInt(k);P[i]-=pB**BigInt(s)*c;test(p,s,P,Q);
 }}
}
// Actual fixed D0 finite signed moment controls, no actual depth-one prime claimed.
const rows=[[0,0,0,0,0],[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]];
function mp(a,e,m){let z=1n;while(e){if(e&1n)z=mod(z*a,m);a=mod(a*a,m);e>>=1n}return z}
function inv(a,p){a=mod(a,p);for(let b=1n;b<p;b++)if(a*b%p===1n)return b;throw Error("unit")}
function fib(n){let a=0n,b=1n;for(let i=0n;i<n;i++)[a,b]=[b,a+b];return a}
for(let pn of [3,7,11,13,17]){let p=BigInt(pn),q=pn-1,N=pn,M=p*p,K=p**3n,f=Array(N).fill(0n),Q=Qpoly(pn,0),l=Q.length-1;
 for(let a=1n;a<p;a++){let t=mp(mp(a,p,K),p,K),ti=mp(t,p-2n,K);for(let j=0;j<N;j++){let b=mod(t*mp(1n+p,BigInt((N-j)%N),M),M);A(b>0&&b%p,"actual cell");f[j]=mod(f[j]+BigInt(rows[Number(M%5n)][Number(b%5n)])*ti,K);C.actualCells++}}
 let F=[0n];for(let j=0;j<N;j++)F=add(F,yp(j).map(x=>x*f[j]));let E=rem(F,Q),G=leading(E,p,l),chi=p%5n===1n||p%5n===4n?1n:-1n,C0=fib(p-chi);A(C0%p===0n&&C0%(p*p)!==0n&&G.v===0&&mod(E[0],p)===mod(chi*C0/p,p),"actual D0 signed moment");C.actualD0++}
console.log(JSON.stringify(C));
