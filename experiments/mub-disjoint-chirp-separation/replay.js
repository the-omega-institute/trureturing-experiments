// Exact arithmetic in Q[t,s,w]/(t^4-3,s^2-2,w^2+w+1).
// t is positive 3^(1/4), s=sqrt(2), w=omega. No floating-point arithmetic.
"use strict";
const abs=n=>n<0n?-n:n;
function gcd(a,b){a=abs(a);b=abs(b);while(b){const t=a%b;a=b;b=t;}return a;}
function q(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("denominator0");if(d<0n){n=-n;d=-d;}let g=gcd(n,d);return[n/g,d/g];}
const qa=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]), qm=(x,y)=>q(x[0]*y[0],x[1]*y[1]), qn=x=>[-x[0],x[1]];
const sz=16, idx=(i,j,k)=>i+4*j+8*k;
const Z=()=>Array.from({length:sz},()=>q(0));
function mono(i,j,k,n=1,d=1){let r=Z();r[idx(i,j,k)]=q(n,d);return r}
const C=(n,d=1)=>mono(0,0,0,n,d), T=mono(1,0,0), S=mono(0,1,0), W=mono(0,0,1);
const add=(x,y)=>x.map((v,i)=>qa(v,y[i])), neg=x=>x.map(qn), sub=(x,y)=>add(x,neg(y));
function mul(x,y){let z=Z();for(let a=0;a<sz;a++)if(x[a][0])for(let b=0;b<sz;b++)if(y[b][0]){
 let i=a%4+b%4,j=(a>>2&1)+(b>>2&1),k=(a>>3)+(b>>3),v=qm(x[a],y[b]);
 if(i>=4){i-=4;v=qm(v,q(3))}if(j>=2){j-=2;v=qm(v,q(2))}
 if(k<2){let p=idx(i,j,k);z[p]=qa(z[p],v)}else{for(let h=0;h<2;h++){let p=idx(i,j,h);z[p]=qa(z[p],qn(v))}}
 }return z}
const pow=(x,n)=>{let r=C(1);while(n-->0)r=mul(r,x);return r};
const scale=(x,n,d=1)=>x.map(v=>qm(v,q(n,d)));
const conj=x=>{let r=Z();for(let j=0;j<8;j++){r[j]=qa(x[j],qn(x[j+8]));r[j+8]=qn(x[j+8]);}return r};
const re=x=>scale(add(x,conj(x)),1,2);
const abs2=x=>mul(x,conj(x));
const sum=xs=>xs.reduce(add,C(0)), prod=xs=>xs.reduce(mul,C(1)), eq=(a,b)=>a.every((v,i)=>v[0]===b[i][0]&&v[1]===b[i][1]);
let assertions=0;function ck(a,b,msg){assertions++;if(!eq(a,b))throw Error(msg+" "+assertions)}
const V=x=>prod([sub(x[0],x[1]),sub(x[1],x[2]),sub(x[2],x[0])]);
const wp=i=>pow(W,(i%3+3)%3);
const dft=(x,k)=>scale(sum(x.map((v,m)=>mul(v,wp(-k*m)))),1,3);
const cyc=x=>x.map((_,m)=>mul(conj(x[(m+1)%3]),x[(m+2)%3]));
const imagTwice=x=>sub(x,conj(x)); // avoid division by i; 2i*Im
const sqrt3=pow(T,2);
const sixSqrt3Im=x=>scale(mul(sub(x,conj(x)),sub(W,conj(W))),-3); // (2i Im)*(i sqrt3)*(-3)
function oneComponent(alpha){
 const x=alpha.map(abs2),L=cyc(alpha),A=dft(L,1),C0=dft(L,-1),K=mul(A,conj(C0)),y=L.map(abs2);
 ck(sum(L),C(0),"autocorrelation");
 for(let m=0;m<3;m++)ck(L[m],add(mul(A,wp(m)),mul(C0,wp(-m))),"DFT reconstruction");
 ck(add(pow(A,3),pow(C0,3)),prod(x),"cubic product");
 ck(V(y),neg(sixSqrt3Im(pow(K,3))),"Vandermonde harmonic");
 ck(V(y),neg(mul(prod(x),V(x))),"Vandermonde product");
 return {x,L,A,C0};
}

const h=scale(sub(sqrt3,C(1)),1,2);
const ur=scale(add(T,mul(S,h)),1,2),lr=scale(sub(T,mul(S,h)),1,2);
const alpha=[scale(S,1,2),neg(lr),ur],beta=[scale(S,1,2),ur,neg(lr)];
const p=oneComponent(alpha),r=oneComponent(beta),A=p.A,B=r.A,C0=p.C0,D=r.C0;
for(let i=0;i<3;i++)ck(add(p.x[i],r.x[i]),C(1),"actual unit quaternion row");
const tau=imagTwice(pow(A,3));
if(eq(tau,C(0)))throw Error("not independent");
let lines=0, measurements=0, phaseActs=0;
for(let sigma of [-1,1])for(let b=0;b<3;b++){
 const ac=sigma===1?C0:A,bc=sigma===1?D:B;
 const u=mul(wp(-b),ac),v=mul(wp(-b),bc),d=add(u,conj(v));
 const chirp=[0,1,2].map(i=>wp(sigma*i*i+b*i));
 let x=[],y=[];
 for(let j=0;j<3;j++){
  let a=scale(sum(alpha.map((z,i)=>mul(mul(conj(chirp[i]),z),wp(i*j)))),1,3);
  let bq=scale(sum(beta.map((z,i)=>mul(mul(conj(chirp[i]),z),wp(-i*j)))),1,3);
  let prob=add(abs2(a),abs2(bq));x.push(prob);
  ck(prob,add(C(1,3),scale(re(mul(d,wp(j))),2,3)),"literal chirp measurement");
  y.push(sub(prob,C(1,3)));
  const f=scale(sum(chirp.map((z,i)=>mul(z,wp(-i*j)))),1,3);
  ck(abs2(f),C(1,3),"chirp MU to Fourier");
  measurements++;
 }
 ck(sum(x),C(1),"probability normalization");
 ck(sum(y.map(t=>pow(t,2))),scale(abs2(d),2,3),"measurement l2 identity");
 ck(add(pow(u,3),pow(conj(v),3)),mul(d,add(sub(pow(u,2),mul(u,conj(v))),pow(conj(v),2))),"cube factorization");
 ck(imagTwice(add(pow(u,3),pow(conj(v),3))),scale(tau,-2*sigma),"obstruction sign");
 if(eq(d,C(0)))throw Error("flat chirp measurement");
 // Phase-space parity P_{a,t}, t=2sigma*a+b, after choosing multiplication factor 2t(i-a).
 for(let a=0;a<3;a++){
  // Solve 2t -4sigma*a -2b=0 mod3, i.e. t=2sigma*a+b.
  let t=2*sigma*a+b;
  for(let i=0;i<3;i++){
   ck(mul(wp(2*t*(i-a)),chirp[(2*a-i+6)%3]),chirp[i],"chirp fixed under parity");
   phaseActs++;
  }
 }
 lines++;
}
console.log(JSON.stringify({status:"PASS",assertions,lines,measurements,phaseActs}));
