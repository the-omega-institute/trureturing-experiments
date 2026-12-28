'use strict';
const assert=require('node:assert/strict');
const C={factors:0,rootGradeChecks:0,resonantContacts:0,mixedTowers:0,incrementChecks:0,depthCertificates:0,degreeCertificates:0,unramifiedBoundaryProfiles:0,unramifiedRootDistances:0,powerBasisChecks:0};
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
for(let pn of [3,7,11]){
 const p=BigInt(pn),J=pn===3?4:3,Fs=[];
 for(let d=1;d<=8;d++)for(let a=1;a<=4;a++)if(gcd(a,d)===1){let P=Array(d+1).fill(0n);P[0]=p**BigInt(a);P[d]=1n;Fs.push({P,a,d})}
 for(let r=2;r<=4;r++)Fs.push({P:[-(p+p**BigInt(r)),1n],a:1,d:1});
 for(let j=1;j<=(pn===3?3:1);j++)for(let r=1;r<=3;r++)for(let i of [0,1]){let P=Q(pn,j),d=P.length-1;P[i]-=(i===0&&r===1?2n:1n)*p**BigInt(r);Fs.push({P,a:1,d,res:[j,r*d+i]})}
 for(let f of Fs){const {P,a,d}=f,R=makeRing(P);f.depth=vp(P.reduce((s,c,i)=>s+c*p**BigInt(i),0n),p);assert.ok(Number.isFinite(f.depth));f.inc=[];f.base=[];f.resonant=[];const gamma=R.add(R.one,R.T);
 for(let j=1;j<=J;j++){const H=(pn-1)*pn**(j-1),z=R.pow(gamma,pn**(j-1));let q=R.vec([]),y=R.one;for(let t=0;t<pn;t++){q=R.add(q,y);y=R.mul(y,z)}const v=vp(R.norm(q),p);assert.ok(Number.isFinite(v));let base=Math.min(d,H*a);assert.ok(v>=base);if(H*a!==d)assert.equal(v,base);else{f.resonant.push(j);assert.equal(d%H,0);if(f.res&&f.res[0]===j)assert.equal(v,f.res[1]);C.resonantContacts++}f.inc.push(v);f.base.push(base);C.rootGradeChecks++}C.factors++;
 }
 for(let i=0;i<Fs.length;i++)for(let j=i;j<Fs.length;j++){
 const F=[Fs[i],Fs[j],Fs[(i*7+j*11)%Fs.length]],D=F.reduce((a,b)=>a+b.depth,0),l=F.reduce((a,b)=>a+b.d,0);let inc=[],baseline=[],rho=[];
 for(let r=0;r<J;r++){let H=(pn-1)*pn**r,a=F.reduce((s,b)=>s+b.inc[r],0),c=F.reduce((s,b)=>s+b.base[r],0),R=F.reduce((s,b)=>s+(b.resonant.includes(r+1)?b.d/H:0),0);assert.ok(c<=Math.min(l,H*D)&&a>=c);if(r)assert.ok(c>=baseline[r-1]);if(a>c)assert.ok(R>0);inc.push(a);baseline.push(c);rho.push(R);C.incrementChecks++}assert.ok(rho.reduce((a,b)=>a+b,0)<=D);C.depthCertificates++;
 let S=[];for(let r=0;r<J;r++)if(inc[r]>Math.min(l,(pn-1)*pn**r*D)||(r+1<J&&inc[r+1]<inc[r]))S.push(r);
 assert.ok(S.length<=D);assert.ok(S.reduce((a,b)=>a+(pn-1)*pn**b,0)<=l);C.degreeCertificates++;C.mixedTowers++;
 }
}
// Synthetic residue-degree-two boundary: literal integral C_j[c] with c^2=d0 nonsquare.
for(let [pn,j,d0] of [[3,1,2],[3,2,2],[3,3,2],[7,1,3]]){
 const p=BigInt(pn),P=Q(pn,j),R=makeRing(P),H=R.d,N=pn**j,h=pn**(j-1),zero=R.vec([]),one=[R.one,zero],alpha=[R.T,zero],c=[zero,R.one],D=BigInt(d0);
 const scale=(a,c)=>a.map(x=>x*c),add=(a,b)=>[R.add(a[0],b[0]),R.add(a[1],b[1])],sub=(a,b)=>[R.sub(a[0],b[0]),R.sub(a[1],b[1])];
 function mul(a,b){return [R.add(R.mul(a[0],b[0]),scale(R.mul(a[1],b[1]),D)),R.add(R.mul(a[0],b[1]),R.mul(a[1],b[0]))]}
 function pow(a,n){let z=one;while(n){if(n%2)z=mul(z,a);a=mul(a,a);n=Math.floor(n/2)}return z}
 const grade=a=>Math.min(...a.flatMap(v=>v.map((x,i)=>H*vp(x,p)+i))),zeta=add(one,alpha),roots=[];
 for(let i=1;i<N;i++)if(i%pn)roots.push(sub(pow(zeta,i),one));
 for(let r=1;r<=j;r++){const t=pn**(r-1),beta=add(alpha,mul(c,pow(alpha,t)));assert.equal(grade(beta),1);let max=0,prod=one;for(let a of roots){let x=sub(beta,a);max=Math.max(max,grade(x));prod=mul(prod,x);C.unramifiedRootDistances++}assert.equal(max,t);assert.equal(grade(prod),r*H);
 let cols=[],b=one;for(let i=0;i<2*H;i++){cols.push(b.flat());b=mul(b,beta)}assert.ok(det(Array.from({length:2*H},(_,i)=>cols.map(x=>x[i])))!==0n);C.powerBasisChecks++;C.unramifiedBoundaryProfiles++}
}
console.log(JSON.stringify(C));
