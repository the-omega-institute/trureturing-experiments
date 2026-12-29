// Exact finite ring determinant replay; synthetic boundary controls, not WSS primes.
const C={profiles:0,unitNorms:0,nonzero:0,zero:0,chainBasis:0,directRoot:0,constantNorm:0};
const assert=(x,m)=>{if(!x)throw Error(m)};
const mod=(x,m)=>(x%m+m)%m;
function inv(x,m){let a=mod(x,m),b=m,u=1n,v=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v]}assert(a===1n,"inverse");return mod(u,m)}
function choose(n,i){let x=1n;for(let j=1;j<=i;j++)x=x*BigInt(n-j+1)/BigInt(j);return x}
function Q(p,s){let h=p**s,d=(p-1)*h;return Array.from({length:d+1},(_,i)=>{let v=0n;for(let a=0;a<p;a++)if(a*h>=i)v+=choose(a*h,i);return v})}
function detNorm(P,H,M,p){let n=P.length-1,A=Array.from({length:n},()=>Array(n).fill(0n)),v=Array(n).fill(0n);for(let i=0;i<H.length;i++)v[i]=mod(H[i],M);for(let j=0;j<n;j++){for(let i=0;i<n;i++)A[i][j]=v[i];let t=v[n-1];v=[0n,...v.slice(0,-1)].map((x,i)=>mod(x-t*P[i],M))}let D=1n;for(let i=0;i<n;i++){let k=i;while(k<n&&A[k][i]%p===0n)k++;assert(k<n,"unit matrix");if(k!==i){[A[i],A[k]]=[A[k],A[i]];D=-D}let a=A[i][i],z=inv(a,M);D=mod(D*a,M);for(let j=i+1;j<n;j++){let q=mod(A[j][i]*z,M);if(q)for(let k=i+1;k<n;k++)A[j][k]=mod(A[j][k]-q*A[i][k],M)}}return mod(D,M)}
function logder(H,n,p){let b=Array(n+1).fill(0n),z=inv(H[0],p);for(let i=1;i<=n;i++){let x=BigInt(i)*(H[i]||0n);for(let j=1;j<i&&j<H.length;j++)x-=H[j]*b[i-j];b[i]=mod(x*z,p)}return b}
function sums(B,n,p){let S=Array(n+1).fill(0n);for(let j=1;j<=n;j++)if(j%Number(p))for(let i=j;i<=n;i*=Number(p))S[j]=mod(S[j]+B[n-i],p);return S}
function fromBvec(v,n,p){let H=Array(n).fill(0n);H[0]=1n;for(let i=1;i<n;i++)if(i%Number(p)){let b=logder(H,i,p)[i],a=mod((b-v[i])*inv(BigInt(i),p),p);for(let j=n-1;j>=i;j--)H[j]=mod(H[j]-a*H[j-i],p)}return H}
let seed=391;function rnd(p){seed=(seed*48271)%2147483647;return BigInt(seed%p)}
for(let [pn,s,r] of [[3,2,1],[3,3,1],[3,3,2],[5,2,1]]){let p=BigInt(pn),q=Q(pn,s),n=q.length-1,k=p**BigInt(r+1),M=k*p;for(let mode=0;mode<(n>50?3:8);mode++){
let B=Array(n).fill(0n);B[0]=1n+ rnd(pn-1);if(mode===1)B[n-n/pn]=-B[0];else if(mode>1)for(let i=1;i<n;i++)B[i]=rnd(pn);if(mode===2){let S=sums(B,n,p);for(let j=1;j<=n;j++)if(j%pn)B[n-j]-=S[j]}let P=q.map((x,i)=>x+k*(B[i]||0n)),S=sums(B,n,p);C.profiles++;if(S.some(x=>x!==0n))C.nonzero++;else C.zero++;assert(mod(P[0]/p, p**BigInt(r+1))===mod(1n+p**BigInt(r)*B[0],p**BigInt(r+1)),"uniformizer norm");C.constantNorm++;
let Hs=[[1n,-1n],[1n,1n],[2n,1n]];if(pn===3)Hs[2]=[2n,1n];for(let i=0;i<3;i++)Hs.push(Array.from({length:n},(_,j)=>j===0?1n:rnd(pn)));
let j=S.findIndex(x=>x!==0n);if(j<0)j=1;let v=Array(n+1).fill(0n);v[j]=1n;let H=fromBvec(v,n,p);let b=logder(H,n,p);for(let j=1;j<=n;j++)if(j%pn){assert(b[j]===v[j],"independent b");C.chainBasis++}Hs.push(H);
for(let H of Hs){let b=logder(H,n,p),R=detNorm(P,H,M,p),R0=detNorm(q,H,M,p);assert(R0===1n,"cyclotomic comparison");assert((R-1n)%k===0n,"unit inclusion");let t=0n,u=0n;for(let i=1;i<=n;i++){t-=B[n-i]*b[i];u-=S[i]*b[i];if(i%pn===0)assert(b[i]===b[i/pn],"Frobenius logder")}assert(mod(t,p)===mod(u,p)&&mod(t,p)===mod((R-1n)/k,p),"exact norm defect");C.unitNorms++;if(H.length===2){let a=mod(-H[1]*inv(H[0],p),p),x=0n;for(let i=0;i<n;i++)x+=B[i]*a**BigInt(n-i);assert(mod(x,p)===mod(t,p),"linear direct root");C.directRoot++}}
}}

function rem(P,H,M){let n=P.length-1,v=H.map(x=>mod(x,M));while(v.length>n){let z=v.pop(),d=v.length-n;for(let i=0;i<n;i++)v[d+i]=mod(v[d+i]-z*P[i],M)}while(v.length<n)v.push(0n);return v}
function mul(A,B,M){let R=Array(A.length+B.length-1).fill(0n);for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)R[i+j]=mod(R[i+j]+A[i]*B[j],M);return R}
function prep(F,d,p,k){let m=F.length-1,G=Array(d+1).fill(0n);G[d]=1n;let V=F.slice(d).map(x=>mod(x,p)),V0=V.slice(),zz=inv(V0[0],p);for(let a=1;a<k;a++){let z=p**BigInt(a),q=z*p,R=mul(G,V,q),E=F.map((x,i)=>mod(x-(R[i]||0n),q)/z),B=Array(d).fill(0n);for(let i=0;i<d;i++){let x=E[i];for(let j=0;j<i;j++)x-=B[j]*(V0[i-j]||0n);B[i]=mod(x*zz,p)}let T=mul(B,V0,p);for(let i=0;i<d;i++)assert(mod(E[i]-(T[i]||0n),p)===0n,"Hensel lower");for(let i=0;i<d;i++)G[i]+=z*B[i];for(let i=0;i<V.length;i++)V[i]+=z*mod(E[d+i]-(T[d+i]||0n),p)}return G}
C.fullConductor=0;C.normGenerators=0;C.fullNormChecks=0;C.diagonal=0;C.preparation=0;
for(let mode=0;mode<8;mode++){let p=3n,pn=3,s=2,r=1,q=Q(pn,s),n=q.length-1,z=p**BigInt(r+1),M=p**BigInt(s+1),B=Array(n).fill(0n);B[0]=1n+ rnd(2);if(mode%2)B[n-n/pn]=-B[0];else if(mode>=2)B[n-1]=1n;let P=q.map((x,i)=>x+z*(B[i]||0n)),a=s+1;for(let i=1;i<n*(s+1);i++){let H=Array(i+1).fill(0n);H[0]=1n;H[i]=-1n;let N=detNorm(P,rem(P,H,M),M,p);assert((N-1n)%z===0n,"norm generator inclusion");if((N-1n)%M!==0n)a=r+1;C.normGenerators++}assert(a===(mode%2?s+1:r+1),"full a vs chain");C.fullConductor++;let u=P[0]/p,moda=p**BigInt(a),order=p**BigInt(a-r),v=1n;for(let j=1n;j<=order;j++){v=mod(v*u,moda);assert((v===1n)===(j===order),"diagonal exact order");C.diagonal++}for(let t=0;t<10;t++){let H=Array.from({length:n},(_,i)=>i===0?1n:rnd(pn));let N=detNorm(P,H,M,p);assert((N-1n)%moda===0n,"every sampled norm");C.fullNormChecks++}
let k=s+2,MM=p**BigInt(k),F=mul(P,[1n,2n,1n],MM);while(F.length<=k*n)F.push(0n);F[k*n]=1n;let G=prep(F,n,p,k);assert(G.every((x,i)=>mod(x-P[i],MM)===0n),"actual-type preparation stability");C.preparation++;
}
console.log(JSON.stringify(C));
