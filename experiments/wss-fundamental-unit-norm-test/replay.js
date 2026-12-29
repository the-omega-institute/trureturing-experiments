// Finite norm-generator reduction; exact modular integer arithmetic, pure local number theory.
function assert(x){if(!x)throw Error("assert")}
const mod=(x,M)=>((x%M)+M)%M;
function choose(n,k){let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z}
function inv(a,M){for(let i=1;i<M;i++)if(a*i%M===1)return i;throw Error("nonunit")}
function vp(a,p,k){if(a===0)return k;let t=0;while(a%p===0&&t<k){a/=p;t++}return t}
function panel(p,s,r,type){
const h=p**s,e=(p-1)*h,ph=p*h,k=s+1,M=p**k,coef=Array(e).fill(0);
for(let j=0;j<p;j++)for(let i=0;i<=j*h && i<e;i++)coef[i]=mod(coef[i]+Number(choose(j*h,i)%BigInt(M)),M);
if(type<3){coef[0]=mod(coef[0]+p**(r+1),M);if(type===1)coef[e-e/p]=mod(coef[e-e/p]-p**(r+1),M);if(type===2)coef[e-1]=mod(coef[e-1]+2*p**(r+1),M)}
const step=a=>{let b=Array(e).fill(0),z=a[e-1];for(let j=0;j<e;j++)b[j]=mod((j?a[j-1]:0)-z*coef[j],M);return b};
let powers=[Array(e).fill(0)];powers[0][0]=1;
for(let i=1;i<=e*k+e;i++)powers.push(step(powers.at(-1)));
function det(i){let A=Array.from({length:e},(_,row)=>Array.from({length:e},(_,col)=>mod((row===col?1:0)-powers[i+col][row],M)));let d=1;
for(let j=0;j<e;j++){let row=j;while(row<e&&A[row][j]%p===0)row++;assert(row<e);if(row!==j){[A[row],A[j]]=[A[j],A[row]];d=mod(-d,M)}let q=A[j][j],v=inv(q,M);d=mod(d*q,M);for(let a=j+1;a<e;a++){let c=mod(A[a][j]*v,M);for(let b=j;b<e;b++)A[a][b]=mod(A[a][b]-c*A[j][b],M)}}return d}
let full=k,small=k,total=0,reduce=0;
for(let i=1;i<e*k;i++){let d=vp(mod(det(i)-1,M),p,k);full=Math.min(full,d);total++;if((i<ph&&i%p!==0)||i===ph){small=Math.min(small,d);reduce++}}
assert(full===small);assert(reduce===e+1);
return {p,s,r,type,full,small,total,reduce}}
function run(){let out=[];for(const [p,s,r] of [[3,1,1],[3,2,1],[3,3,1],[3,3,2],[5,1,1],[7,1,1]])for(let type=0;type<4;type++)out.push(panel(p,s,r,type));return out}

console.log(JSON.stringify(run()));
