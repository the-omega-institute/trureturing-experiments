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

const C={synthetic:0,boundaries:0,residualSign:0,momentSign:0,outerWilson:0,asOrbit:0,diagonal:0,unitResidual:0,sharpNorm:0,sharpBoundary:0,sharpParameter:0,actualD0:0,actualCells:0};
function inv(a,p){for(let i=1n;i<p;i++)if(mod(a*i,p)===1n)return i;throw Error("unit")}
function check(pn,s,r,P,Q,expected=null){
 const p=BigInt(pn),h=pn**s,l=(pn-1)*h,t=pn**r,n0=pn**(s-r),q0=pn*n0,mm=(r+1)*l,D=Q.map((x,i)=>x-P[i]);
 A(P[l]===1n&&P.slice(0,l).every(x=>x%p===0n)&&vp(P[0],p)===1&&mod(P[0]/p,p)===1n,"Eisenstein strict");
 let L=leading(D,p,l);A(L.v===mm&&L.idx===0,"exact boundary min");let kap=mod(D[0]/p**BigInt(r+1),p),c=mod(-kap,p);A(c!==0n,"nonzero twist");
 let leadQ=L.c;A(leadQ===mod((r%2?1n:-1n)*kap,p),"Qβ normalized lead");
 // Compute all actual coefficients of Q(β+β^t X)/Q(β) mod the maximal ideal.
 let RQ=Array(l+1).fill(0n),RP=Array(l+1).fill(0n);RQ[0]=1n;
 for(let i=1;i<=l;i++){let x=leading(hasse(Q,i),p,l),y=leading(hasse(P,i),p,l);A(x.v+i*t>=mm&&y.v+i*t>=mm,"shell coefficient integral");
 if(x.v+i*t===mm)RQ[i]=mod(x.c*inv(leadQ,p),p);
 if(y.v+i*t===mm)RP[i]=mod(y.c*inv(leadQ,p),p)}
 let cInv=inv(c,p);A(RQ.every((x,i)=>x===(i===0?1n:i===q0?cInv:i===n0?mod(-cInv,p):0n)),"full normalized Q Artin-Schreier residual");
 A(RP.every((x,i)=>x===(i===0?0n:RQ[i])),"full normalized P residual");C.residualSign++;
 // Independent exact outer normalized residue product from primitive exponent shells.
 let outer=1n;for(let j=0;j<r;j++){let same=1n,repeat=BigInt(pn**(s-j));for(let u=1;u<pn;u++){if(j===0&&u===pn-1)continue;same=mod(same*(-BigInt(u)),p)}outer=mod(outer*mp(same,repeat,p),p);C.outerWilson++}
 A(outer===mod(r%2?-1n:1n,p)&&c===mod(leadQ*inv(outer,p),p),"outer sign and c");
 // Finite signed-style leading constant, no P factorization in coefficient readout.
 const U=[2n,1n,-1n],E=rem(mul(P,U),Q),E0=mod(E[0]/p**BigInt(r+1),p);A(E.every(x=>x%p**BigInt(r+1)===0n)&&leading(E,p,l).v===mm,"finite moment grade");
 A(mod(E0*inv(U[0],p),p)===c,"exact normalized finite E_0 twist");C.momentSign++;
 if(expected!==null)A(c===mod(expected,p),"sharp independently prescribed Kummer twist");C.synthetic++;C.boundaries++;return c;
}
function mp(a,e,m){let v=1n;while(e){if(e&1n)v=mod(v*a,m);a=mod(a*a,m);e>>=1n}return v}
for(let [pn,s] of [[3,1],[3,2],[3,3],[3,4],[7,1],[7,2],[11,1]]){let p=BigInt(pn),Q=Qpoly(pn,s),l=Q.length-1;for(let r=1;r<=s;r++)for(let kap=1;kap<pn;kap++){
 let P=Q.slice();P[0]-=p**BigInt(r+1)*BigInt(kap);check(pn,s,r,P,Q,mod(-BigInt(kap),p));
 let B=P.slice();for(let i of [1,Math.floor(l/2),l-1])B[i]+=p**BigInt(r+2)*BigInt(i%3-1);check(pn,s,r,B,Q,mod(-BigInt(kap),p));
}}
// Exact finite Artin-Schreier and diagonal-group orientation controls.
for(let pn of [3,7,11,13,17]){let p=BigInt(pn);for(let c=1;c<pn;c++){
 let H=Array(pn+1).fill(0n);H[0]=mod(-BigInt(c),p);H[1]=p-1n;H[pn]=1n;let Z=rem([0n,1n],H),a=Z;
 function mulMod(x,y){return rem(mul(x,y),H).map(v=>mod(v,p))}
 function powMod(x,k){let z=rem([1n],H);while(k){if(k&1)z=mulMod(z,x);k>>=1;if(k)x=mulMod(x,x)}return z}
 for(let j=1;j<=pn;j++){a=powMod(a,pn);A(a[0]===mod(BigInt(j*c),p)&&a[1]===1n&&a.slice(2).every(x=>x===0n),"AS Frobenius orbit");C.asOrbit++}
 let count=0;for(let x=0;x<pn;x++)for(let y=0;y<pn;y++){let fixed=(x+c*y)%pn===0;A(fixed===(mod(BigInt(x),p)===mod(-BigInt(c*y),p)),"diagonal orientation");if(fixed)count++}
 A(count===pn,"diagonal order");C.diagonal++;
 }
 // Explicit a_ur polynomial [(1+ℓ Z)^p−1−ℓ^p]/ℓ^p; coefficient grades and residues.
 let H=Qpoly(pn,0),l=pn-1;for(let i=1;i<pn;i++){let vi=l*vp(bc(pn,i),p)+i-pn;A(i===1?vi===0:vi>0,"unramified unit residual");if(i===1){let power=Array(l+1).fill(0n);power[l]=1n;let R=rem(power,H);A(R[0]===-p&&R.slice(1).every(x=>x%p===0n),"cyclotomic exact ell^(p−1)/p residue -1");}C.unitResidual++}
}
// Independently construct every tested boundary twist via exact norm over K=C_r.
function radd(a,b,H){return rem(add(a,b),H)}
function rmul(a,b,H){return rem(mul(a,b),H)}
function rpow(a,n,H){let z=rem([1n],H);while(n){if(n&1)z=rmul(z,a,H);n>>=1;if(n)a=rmul(a,a,H)}return z}
function rcompose(a,x,H){let z=rem([0n],H);for(let i=a.length-1;i>=0;i--)z=radd(rmul(z,x,H),[a[i]],H);return z}
function normLinear(b,pn,r,H){let z=[rem([1n],H)],q=pn**r;
 for(let a=1;a<q;a++)if(a%pn){let x=rem(add(yp(a),[-1n]),H),v=rcompose(b,x,H),n=Array.from({length:z.length+1},()=>rem([0n],H));for(let j=0;j<z.length;j++){n[j]=radd(n[j],rmul(z[j],v.map(x=>-x),H),H);n[j+1]=radd(n[j+1],z[j],H)}z=n}
 A(z.every(v=>v.slice(1).every(x=>x===0n)),"rational norm");return z.map(x=>x[0])}
for(let [pn,s,r] of [[3,1,1],[3,2,1],[3,2,2],[3,3,1],[3,3,2],[3,3,3],[7,1,1],[7,2,1],[11,1,1]]){
 let p=BigInt(pn),H=Qpoly(pn,r-1),Q=Qpoly(pn,s),l=Q.length-1,q0=pn**(s-r+1),eta=rem([1n,1n],H),ell=radd(rpow(eta,pn**(r-1),H),[-1n],H),aur=radd(rpow(ell,pn,H),[1n],H);
 // η a_ur^c independently fixes the chosen diagonal Kummer class.
 for(let c=1;c<pn;c++){let b=rmul(eta,rpow(aur,c,H),H),R=normLinear(b,pn,r,H),P=[0n];for(let i=0;i<R.length;i++)P=add(P,yp(q0*i).map(v=>v*R[i]));
 A(P.length===l+1&&P[l]===1n&&vp(P[0],p)===1,"global irreducible Eisenstein norm");
 let pp=P.reduce((z,v,i)=>z+v*p**BigInt(i),0n);A(vp(pp,p)===1,"abstract D1");
 check(pn,s,r,P,Q,BigInt(c));C.sharpNorm++;C.sharpBoundary++;C.sharpParameter++;
 }
}

const rows=[[0,0,0,0,0],[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]];
function fib(n){let a=0n,b=1n;for(let i=0n;i<n;i++)[a,b]=[b,a+b];return a}
for(let pn of [3,7,11,13,17]){let p=BigInt(pn),N=pn,M=p*p,K=p**3n,f=Array(N).fill(0n),Q=Qpoly(pn,0),l=Q.length-1;
 for(let a=1n;a<p;a++){let t=mp(mp(a,p,K),p,K),ti=mp(t,p-2n,K);for(let j=0;j<N;j++){let b=mod(t*mp(1n+p,BigInt((N-j)%N),M),M);A(b>0&&b%p,"actual unit");f[j]=mod(f[j]+BigInt(rows[Number(M%5n)][Number(b%5n)])*ti,K);C.actualCells++}}
 let F=[0n];for(let j=0;j<N;j++)F=add(F,yp(j).map(x=>x*f[j]));let E=rem(F,Q),G=leading(E,p,l),chi=pn%5===1||pn%5===4?1n:-1n,C0=fib(p-chi);A(C0%p===0n&&C0%(p*p)!==0n&&G.v===0&&mod(E[0],p)===mod(chi*C0/p,p),"actual D0");C.actualD0++}

console.log(JSON.stringify(C));
