function replay(){
const mod=(x,m)=>((x%m)+m)%m;
function choose(n,j){let q=1n;for(let k=1;k<=j;k++)q=q*BigInt(n-k+1)/BigInt(k);return q}
function inv(a,m){let b=0,c=1,t=m,s=a;while(s){let q=Math.floor(t/s);[t,s]=[s,t-q*s];[b,c]=[c,b-q*c]}if(t!==1)throw Error("nonunit");return mod(b,m)}
function result(P,i,m,p){let C=Array(i).fill(0);P.forEach((a,j)=>C[j%i]=mod(C[j%i]+a,m));let A=Array.from({length:i},(_,u)=>Array.from({length:i},(_,v)=>C[mod(u-v,i)]));let d=1;for(let j=0;j<i;j++){let u=j;while(u<i&&A[u][j]%p===0)u++;if(u===i)throw Error("nonunit det");if(u!==j){[A[u],A[j]]=[A[j],A[u]];d=mod(-d,m)}let a=A[j][j],z=inv(a,m);d=mod(d*a,m);for(let u=j+1;u<i;u++){let c=mod(A[u][j]*z,m);if(c===0)continue;for(let v=j+1;v<i;v++)A[u][v]=mod(A[u][v]-c*A[j][v],m)}}return d}
let rows=[],n=0,seed=1;function rand(p){seed=(Math.imul(seed,1664525)+1013904223)|0;return (seed>>>0)%p}
for(let [p,s,r] of [[3,2,1],[3,3,1],[3,3,2],[5,2,1],[3,4,1],[3,5,1],[5,4,1]]){
let h=p**s,L=(p-1)*h,K=s-r,M=p**(s+1),q=p**K,eps=p**(r+1);let Q=Array(L+1).fill(0);
for(let a=0;a<p;a++)for(let j=0;j<=a*h;j++)Q[j]=mod(Q[j]+Number(choose(a*h,j)%BigInt(M)),M);
const D=(2*K-1)*L;
const conv=(A,B)=>{let C=Array(D+1).fill(0),nz=[];for(let j=1;j<B.length;j++)if(B[j])nz.push(j);for(let i=1;i<A.length;i++)if(A[i])for(let j of nz){if(i+j>D)break;C[i+j]=mod(C[i+j]+A[i]*B[j],q)}return C};
const coef=j=>{let u=j,v=0;while(u%p===0){u/=p;v++}let e=(j-1)*(r+1)-v;if(e>=K)return 0;return mod((j%2?1:-1)*p**e*inv(u%q,q),q)};
for(let t=0;t<3;t++){let B=Array(L).fill(0).map(()=>t===2?rand(q):0);B[0]=1;if(t===1)B[L-L/p]=q-1;let P=Q.map((x,j)=>mod(x+eps*(B[j]||0),M));
let A=Array(L+1).fill(0).map((_,j)=>j===0?0:mod(-Q[L-j],q)),F=Array(L+1).fill(0);for(let j=0;j<L;j++)F[L-j]=B[j]%q;
let C=Array(D+1).fill(0);for(let j=0;j<F.length;j++)C[j]=F[j];
for(let t=1;t<K;t++){F=conv(F,A);C=C.map((c,i)=>mod(c+F[i],q))}
let H=C.slice(),G=Array(D+1).fill(0);for(let j=1;j<=K;j++){let a=coef(j);if(a)G=G.map((g,i)=>mod(g+a*H[i],q));if(j<K)H=conv(H,C)}
let obs=0,cond=s+1;let I=[];if(s<=3){for(let i=1;i<=p*h;i++)if(i%p!==0||i===p*h)I.push(i)}else I=[1,2,3,4,5,6,7,8,9,10,11,12,13,17,23,29,31,41,53,67,79,101];
for(let i of I){let v=0;for(let j=i;j<G.length;j+=i)v=mod(v+G[j],q);let a=mod(i*v,q),b=result(P,i,M,p);if(mod(b-1,eps)!==0)throw Error("norm");let z=mod(b-1,M)/eps,w=0;for(let j=1;j<=K;j++){let pow=1;for(let c=0;c<j;c++)pow=mod(pow*z,q);w=mod(w+coef(j)*pow,q)}if(a!==w)throw Error(JSON.stringify({p,s,r,t,i,a,w}));n++;obs++;let vv=0;while(z&&z%p===0){z/=p;vv++}cond=Math.min(cond,z?r+1+vv:s+1)}
rows.push({p,s,r,t,obs,cond,full:s<=3})}}
return {n,rows}}
console.log(JSON.stringify(replay()));
