const ok=x=>{if(!x)throw Error("failed")};let coeff=0, first=0, second=0, third=0, lifts=0;
for(const [p,s,r] of [[3,4,1],[3,5,2],[5,4,1]]){
const h=p**s,w=(p-1)*h,m=w/p,n=m/p,t=n/p,M=p**3,mod=x=>((x%M)+M)%M,inv=x=>{for(let y=1;y<M;y++)if(x*y%M===1)return y;throw Error("not unit")};
function binomRow(N){let a=[],b=1n;for(let j=0;j<=N;j++){a.push(Number(b%BigInt(M)));if(j<N)b=b*BigInt(N-j)/BigInt(j+1)}a[N]=0;return a}
let N=binomRow(p*h),den=binomRow(h),Q=Array(w+1).fill(0),ds=den.map((x,i)=>[i,x]).filter(([i,x])=>i&&x);
for(let j=0;j<=w;j++){let v=N[j];for(let [i,x] of ds){if(i>j)break;v-=x*Q[j-i]}Q[j]=mod(v);if(j%p)ok(Q[j]===0);coeff++}
let A=Q.slice();A[0]=0;let L=A.map(x=>(x/p)%p);ok(L[w]===1);
const zeros=d=>Array(d+1).fill(0),conv=(a,b)=>{let c=zeros(a.length+b.length-2),bs=b.map((x,i)=>[i,x]).filter(([i,x])=>x);for(let i=0;i<a.length;i++)if(a[i])for(let [j,x] of bs)c[i+j]=mod(c[i+j]+a[i]*x);return c};
const add=(a,b,sg=1)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>mod((a[i]||0)+sg*(b[i]||0)));
const fd=a=>{let v=zeros((a.length-1)*p);for(let j=1;j<a.length;j++){v[p*j]=mod(v[p*j]+a[j]);v[j]=mod(v[j]-a[j])}return v};
const row=(a,i)=>{let sum=0;for(let j=i;j<a.length;j+=i)sum=mod(sum+a[j]);return sum};
const chain=(a,i)=>{let v=0;for(let j=i;j<a.length;j*=p)v=mod(v+a[j]);return v};
const scale=(a,q)=>a.map(x=>mod(x*q));
for(let k=0;k<9;k++){
let E=zeros(n);E[n]=1;
if(k%3!==0)E[1+k%p]=1;
if(k%3===0)E[p*(1+k%Math.max(1,t))]=1;
let B0; // D=E(X^p)
let D=zeros(m);for(let j=1;j<=n;j++)D[p*j]=E[j];B0=fd(D);
let C=conv(L,B0),B1=zeros(w);
for(let i=1;i<=w;i++)if(i%p){B1[i]=chain(C,i)%p;if(i>m){ok(B1[i]===((p-(E[i-m]||0))%p));first++}}
let D1=zeros(m);for(let i=1;i<=m;i++)if(i%p)D1[i]=B1[i];D1[m]=k%p;B1=add(B1,fd(D1)).map(x=>x%p);
let eligible=E.every((x,i)=>x===0||i%p===0);ok(B1.every((x,i)=>x===0||i%p===0)===eligible);
let B=add(B0,scale(B1,p)),H=add(add(B,conv(A,B),-1),conv(A,conv(A,B)));
if(r===1)H=add(H,scale(conv(B0,B0),-p*p*inv(2)));
let high=true;
for(let i=w+1;i<p*h;i++)if(i%p){let z=row(H,i);ok(z%(p*p)===0);ok(((z/(p*p))%p+(B1[i-w]||0))%p===0);if(z)high=false;second++}
ok(high===eligible);
if(eligible){let V=zeros(w);for(let i=1;i<=w;i++)if(i%p){ok(chain(H,i)%(p*p)===0);V[i]=(p-chain(H,i)/(p*p))%p;}H=add(H,scale(V,p*p));for(let i=1;i<p*h;i++)if(i%p){ok(row(H,i)===0);third++}lifts++}
}
}
console.log("PASS",{coeff,first,second,third,lifts});