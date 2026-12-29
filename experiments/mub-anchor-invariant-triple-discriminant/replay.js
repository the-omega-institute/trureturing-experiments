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
// Rational-alpha exact controls, strict complementary Heron verified rationally.
// The beta component then exists by triangle closure and a common cyclic phase.
let rationalProfiles=0;
for(let a=1;a<=8;a++)for(let b=1;b<=8;b++)if(a!==b){
 const alpha=[C(a,16),C(b,16),C(-a*b,16*(a+b))];
 const v=oneComponent(alpha);const x=v.x;
 const z=x.map(t=>sub(C(1),t)),zSum=sum(z),zPair=sum(z.map((t,i)=>mul(t,z[(i+1)%3]))),zProd=prod(z);
 const heron=sub(scale(mul(zSum,zProd),4),pow(zPair,2));assertions++;
 if(heron[0][0]<=0n||heron.slice(1).some(v=>v[0]))throw Error("strict complementary Heron");
 ck(V(x),sixSqrt3Im(pow(v.A,3)),"signed anchor invariant");
 if(eq(V(x),C(0)))throw Error("unexpected repeated profile");rationalProfiles++;
}
// A literal full H^3 quaternionic independent triple, both alpha/beta real.
const h=scale(sub(sqrt3,C(1)),1,2);
ck(add(add(scale(pow(h,2),2),scale(h,2)),C(-1)),C(0),"positive h root");
const uroot=scale(add(T,mul(S,h)),1,2),lroot=scale(sub(T,mul(S,h)),1,2);
ck(add(pow(uroot,2),pow(lroot,2)),C(1),"l+u");
ck(mul(uroot,lroot),h,"sqrt(lu)");
const alpha=[scale(S,1,2),neg(lroot),uroot],beta=[scale(S,1,2),uroot,neg(lroot)];
const p=oneComponent(alpha),r=oneComponent(beta);
for(let m=0;m<3;m++)ck(add(p.x[m],r.x[m]),C(1),"unit quaternion rows");
const A=p.A,B=r.A,C0=p.C0,D=r.C0,tau=imagTwice(pow(A,3));
for(let z of [D,conj(B),conj(C0)])ck(imagTwice(pow(z,3)),tau,"common cube imaginary");
if(eq(tau,C(0)))throw Error("example unexpectedly dependent");
const tuple=[A,B,C0,D], tuples=[tuple,[conj(C0),conj(A),B,D],[conj(B),C0,conj(A),D]];
function tensor(v,i,j,k){return re(sum([mul(v[0],wp(i-j+k)),mul(v[1],wp(i-j-k)),mul(v[2],wp(-i-j+k)),mul(v[3],wp(-i-j-k))]));}
for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++){
 const t=tensor(tuple,i,j,k);ck(t,tensor(tuples[1],j,k,i),"anchor b tensor");ck(t,tensor(tuples[2],k,i,j),"anchor c tensor");
 ck(t,re(add(mul(p.L[i],wp(k-j)),mul(r.L[i],wp(-j-k)))),"literal tensor");
}
for(const v of tuples){
 const [a,b,c,d]=v;const P=sub(mul(a,conj(c)),mul(b,conj(d))),k=sub(add(abs2(a),abs2(c)),add(abs2(b),abs2(d)));
 const t=sum(v.map(abs2));ck(scale(abs2(P),4),add(sub(C(1),scale(t,2)),pow(k,2)),"minor norm invariant");
 ck(imagTwice(pow(P,3)),tau,"minor cube invariant");
 ck(scale(re(sum(v.map(z=>pow(z,3)))),2),sub(scale(t,3),C(1)),"sum cubes");
 const x=[0,1,2].map(m=>sub(scale(add(C(1),k),1,2),scale(re(mul(P,wp(2*m))),2)));
 for(let m=0;m<3;m++){let L=add(mul(a,wp(m)),mul(c,wp(-m))),M=add(mul(b,wp(m)),mul(d,wp(-m)));ck(abs2(L),mul(x[(m+1)%3],x[(m+2)%3]),"anchor reconstructed alpha product");ck(abs2(M),mul(sub(C(1),x[(m+1)%3]),sub(C(1),x[(m+2)%3])),"anchor reconstructed beta product")}
 ck(V(x),sixSqrt3Im(pow(a,3)),"all-anchor signed Vandermonde");
}
let gauges=0;
for(let signs=0;signs<16;signs++){
 let match=0;for(let g=0;g<16;g++){let out=signs;for(let j=0;j<4;j++)if(g>>j&1)out^=15^(1<<j);if(out===0)match++}if(match!==1)throw Error("four-face reversal gauge");assertions++;gauges++;
}
// Exact rational Gram lower bound checks, including singular endpoints.
let gramPanels=0;
const real=x=>{if(x.slice(1).some(v=>v[0]))throw Error("expected rational");return x[0]};
const ge=(x,y)=>real(sub(x,y))[0]>=0n;
function psdDiagOff(diag,off){if(!ge(diag,C(0)))return false;for(const a of off)if(!ge(pow(diag,2),pow(a,2)))return false;
 return ge(add(sub(pow(diag,3),mul(diag,sum(off.map(x=>pow(x,2))))),scale(prod(off),2)),C(0))}
function gram(l,u,t){
 if(!psdDiagOff(C(1),l)||!psdDiagOff(C(1),u))throw Error("PSD endpoints");
 const diff=u.map((x,i)=>sub(x,l[i]));if(diff.some(x=>!ge(x,C(0))||eq(x,C(0))))throw Error("positive differences");
 const m=l.map((x,i)=>add(x,mul(t,diff[i]))),detH=scale(prod(diff),2),tt=mul(t,sub(C(1),t));
 const bound=scale(mul(tt,pow(detH,2)),1,243);
 if(!psdDiagOff(sub(C(1),bound),m))throw Error("lower spectral");
 // Each x_e=(1+g_e)/2, hence delta_e=t(1-t)*(gHigh-gLow)^3/8.
 const ds=diff.map(x=>scale(mul(tt,pow(x,3)),1,8));
 const cubeShapeFree=scale(pow(prod(ds),2),1024n**3n,243n**3n);
 if(!ge(pow(bound,3),cubeShapeFree))throw Error("shape-free lower arithmetic");
 assertions+=2;gramPanels++;
}
for(let a=1;a<=4;a++)for(let b=1;b<=4;b++)for(let c=1;c<=4;c++)for(let n=1;n<5;n++){
 let l=[C(-a,10),C(-b,10),C(-c,10)],u=[C(b,12),C(c,12),C(a,12)];
 gram(l,u,C(n,5));
}
for(let n=1;n<5;n++)gram([C(-1,2),C(-1,2),C(-1,2)],[C(1),C(1),C(1)],C(n,5));
console.log(JSON.stringify({status:"PASS",assertions,rationalProfiles,actualQuaternionTriples:1,anchorTensorEntries:27,allAnchorChecks:3,reversalSignPatterns:gauges,gramPanels}));
