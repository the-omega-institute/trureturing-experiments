const ok=x=>{if(!x)throw Error("assert")}; let groups=0,relations=0,assoc=0,tame=0,variation=0;
const mod=(x,p)=>((x%p)+p)%p; let seed=37;function rand(n){seed=(seed*48271)%2147483647;return seed%n}
for(const p of [3,7,11])for(let d=3;d<=p+1;d++)for(const a of [2,3]){
const L=d-1,m=p**(a-1),wrap=d===p+1;
const params=d===p?Array.from({length:p},(_,W)=>[W,0,0]):wrap?Array.from({length:p*p},(_,i)=>[mod(m/p,p),i%p,Math.floor(i/p)]):[[0,0,0]];
for(const [W,A,S] of params){
function zero(){return Array(L).fill(0)}
function red(C){C=C.slice();if(wrap){const r=mod(C[0],p);C[L-1]-=(C[0]-r)/p;C[0]=r}return C.map(x=>mod(x,p))}
function add(C,D){return red(C.map((x,j)=>x+D[j]))}
function sc(C,t){return red(C.map(x=>x*t))}
function cv(i){const C=zero();C[i]=1;return C}
function beta(C,j){for(let h=0;h<j;h++)C=add(C,[0,...C.slice(0,-1)]);return C}
function norm(C,j){let D=zero();for(let h=0;h<j;h++){D=add(D,C);C=beta(C,1)}return D}
const B=zero();if(d===p)B[L-1]=W;if(wrap){B[L-2]=W;B[L-1]=mod(W*(p+1)/2,p)}
const E=[zero(),0,0],x=[zero(),0,1],y=[zero(),1,0],c=i=>[cv(i),0,0];
function mul(g,h,SS=S){const [C,j,i]=g,[D,k,l]=h;let aD=D.slice();if(wrap)aD[L-1]+=i*A*D[0];const cy=sc(cv(0),i);if(wrap)cy[L-1]+=i*(i-1)/2*A;
aD=add(red(aD),norm(red(cy),k));let R=add(C,beta(aD,j));let J=mod(j+k,p),I=mod(i+l,m);if(wrap)R[L-1]+=SS*Math.floor((j+k)/p);R=red(R);if(i+l>=m)R=add(R,beta(B,J));return [R,J,I]}
function pow(g,n){let r=E;n=BigInt(n);while(n){if(n&1n)r=mul(r,g);g=mul(g,g);n>>=1n}return r}
const ord=BigInt(m)*BigInt(p)**BigInt(d);
function comm(g,h){return mul(mul(g,h),mul(pow(g,ord-1n),pow(h,ord-1n)))}
const eq=(g,h)=>g[1]===h[1]&&g[2]===h[2]&&g[0].every((z,i)=>z===h[0][i]);
ok(eq(pow(x,m),[B,0,0]));ok(eq(pow(y,p),[sc(cv(L-1),S),0,0]));ok(eq(comm(x,y),c(0)));relations+=3;
for(let i=0;i<L;i++){ok(eq(comm(y,c(i)),i+1<L?c(i+1):E));ok(eq(comm(x,c(i)),wrap&&i===0?[sc(cv(L-1),A),0,0]:E));ok(eq(pow(c(i),p),wrap&&i===0?[sc(cv(L-1),-1),0,0]:E));relations+=3}
function sample(){return [Array.from({length:L},()=>rand(p)),rand(p),rand(m)]}
let r=2;if(wrap){for(let h=0;h<p;h++){const u=2+p*h;if(Number(BigInt(u)**BigInt(p-1)%BigInt(p*p))===1){r=u;break}}}
const Ctau=[norm(cv(0),r)];for(let i=1;i<L;i++){const D=Ctau[i-1];Ctau.push(add(beta(D,r),sc(D,-1)))}
function tau(g){let h=E;for(let i=0;i<L;i++)h=mul(h,[sc(Ctau[i],g[0][i]),0,0]);return mul(mul(h,pow(y,r*g[1])),pow(x,g[2]))}
for(let t=0;t<60;t++){const g=sample(),h=sample(),f=sample();ok(eq(mul(mul(g,h),f),mul(g,mul(h,f))));assoc++;ok(eq(tau(mul(g,h)),mul(tau(g),tau(h))));tame++;
if(wrap){const b=mul(g,h,mod(S+1,p)),a0=mul(g,h,S),expected=add(a0[0],sc(cv(L-1),Math.floor((g[1]+h[1])/p)));ok(eq(b,[expected,a0[1],a0[2]]));variation++}}
groups++;
}
}
console.log({groups,relations,assoc,tame,variation})
