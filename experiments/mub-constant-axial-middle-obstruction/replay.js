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



// Exact central-star physical source/target slopes and balance identity.
const I=scale(mul(add(scale(W,2),C(1)),sqrt3),1,3);
const imag0=z=>mul(scale(sub(z,conj(z)),1,2),neg(I));
let pairPanels=0,gates=0,balancePanels=0,chirpCases=0,ditaEntries=0;
function pure(x){if(x.slice(1).some(v=>v[0]))throw Error("not rational");return x[0]}
function div(a,b){let x=pure(a),y=pure(b);return C(x[0]*y[1],x[1]*y[0]);}
for(let n=1;n<=20;n++)for(let d=1;d<=5;d++)for(let eps of [-1,1]){
 const p=C(n,d),q0=C(2*d,n);
 const P=[mul(p,wp(eps)),p,p],Q=[mul(q0,wp(-eps)),q0,q0];
 ck(sum(P.map((z,i)=>mul(z,conj(P[(i+1)%3])))),C(0),"cyclic source closure");
 ck(sum(Q.map((z,i)=>mul(z,conj(Q[(i+1)%3])))),C(0),"cyclic target closure");
 for(let i=0;i<3;i++)for(let j=0;j<3;j++){
  ck(re(prod([P[i],conj(Q[j]),wp(i*j)])),C(-1),"literal physical gate");gates++;
 }
 const x=div(C(1),add(C(1),abs2(p))),y=div(C(1),add(C(1),abs2(q0)));
 ck(mul(y,add(C(1),scale(x,3))),sub(C(1),x),"axial transform");
 ck(mul(sub(add(x,y),C(2,3)),add(C(1),scale(x,3))),scale(pow(sub(x,C(1,3)),2),3),"pair balance square");
 balancePanels++;pairPanels++;
}
// All equal-modulus zero-correlation cubic chirps up to overall phase.
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++){
 const p=[wp(a),wp(b),wp(c)],zero=eq(sum(p.map((z,i)=>mul(z,conj(p[(i+1)%3])))),C(0));
 if(!zero)continue;
 for(let j=0;j<3;j++){
  const x=p.map((z,i)=>mul(z,wp(i*j)));
  let equal=0;for(let i=0;i<3;i++)for(let k=i+1;k<3;k++)if(eq(x[i],x[k]))equal++;
  if(equal!==1)throw Error("each target exactly one collision");assertions++;
 }chirpCases++;
}
// Exact Dita Eq30 exponent permutation/dephasing.
const X=[[1,2],[0,3]],Y=[[0,0],[2,0]],H=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>(i>>1)===(j>>1)?X[i&1][j&1]:Y[i&1][j&1]));
const D=[[0,0,0,0,0,0],[0,2,1,3,3,1],[0,1,2,1,3,3],[0,3,1,2,1,3],[0,3,3,1,2,1],[0,1,3,3,1,2]];
const perm=[0,1,3,4,2,5];
for(let i=0;i<6;i++)for(let j=0;j<6;j++){
 let ri=perm[i],cj=perm[j],a=(H[ri][cj]-H[ri][0]-H[0][cj]+H[0][0]+8)%4;
 if(a!==D[i][j])throw Error("Dita D0 permutation");assertions++;ditaEntries++;
}
// Exact equicorrelation physical inverse and signed-sum exclusion.
let eqPanels=0;
for(let n=1;n<20;n++)for(let signs=0;signs<8;signs++){
 const g=C(n,20),b=[0,1,2].map(i=>C(signs>>i&1?-1:1));
 const ss=pow(sum(b),2),s2=scale(ss,1,3);
 if(eq(s2,add(C(1),scale(g,2))))throw Error("forbidden equicorrelation physical row");
 const inverseNorm=div(sub(C(1),mul(div(g,add(C(1),scale(g,2))),s2)),sub(C(1),g));
 if(eq(inverseNorm,C(1)))throw Error("inverse norm equality");
 assertions+=2;eqPanels++;
}
console.log(JSON.stringify({status:"PASS",assertions,pairPanels,gates,balancePanels,chirpCases,ditaEntries,eqPanels}));
