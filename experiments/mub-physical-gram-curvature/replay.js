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


// All field arithmetic is exact. Real rational Gram cases and Q(sqrt3) Fourier rotations.
const vadd=(a,b)=>a.map((x,i)=>add(x,b[i])),vsub=(a,b)=>a.map((x,i)=>sub(x,b[i])),vs=(a,n)=>a.map(x=>mul(x,n));
const dot=(a,b)=>sum(a.map((x,i)=>mul(x,b[i]))),norm=a=>dot(a,a);
const cr=(a,b)=>[sub(mul(a[1],b[2]),mul(a[2],b[1])),sub(mul(a[2],b[0]),mul(a[0],b[2])),sub(mul(a[0],b[1]),mul(a[1],b[0]))];
const det=(a,b,c)=>dot(a,cr(b,c));
const mv=(X,v)=>X.map(r=>dot(r,v)),tr=X=>[0,1,2].map(i=>X.map(r=>r[i]));
const gram=X=>{let a=tr(X);return a.map(r=>a.map(s=>dot(r,s)))};
const madd=(A,B)=>A.map((r,i)=>vadd(r,B[i])),ms=(A,t)=>A.map(r=>vs(r,t)),msub=(A,B)=>A.map((r,i)=>vsub(r,B[i]));
const mxeq=(A,B,msg)=>A.forEach((r,i)=>r.forEach((x,j)=>ck(x,B[i][j],msg)));
const vex=(a,b,msg)=>a.forEach((x,i)=>ck(x,b[i],msg));
function pure(x){if(x.slice(1).some(v=>v[0]))throw Error("not rational");return x[0]}
function div(a,b){let x=pure(a),y=pure(b);return C(x[0]*y[1],x[1]*y[0]);}
function ge(x,y){return pure(sub(x,y))[0]>=0n;}
const le=(x,y)=>ge(y,x);
function solve(M,b){let d=det(...M),cols=tr(M);return cols.map((r,i)=>div(det(...tr(cols.map((v,j)=>j===i?b:v))),d));}
function sphere(a,b,c){return [C(c*c-a*a-b*b,c*c+a*a+b*b),C(2*a*c,c*c+a*a+b*b),C(2*b*c,c*c+a*a+b*b)]}
function circ(v){return tr([v,[v[2],v[0],v[1]],[v[1],v[2],v[0]]]);}
const raw=[sphere(1,2,3),sphere(2,3,5),sphere(1,-2,4),sphere(2,-1,3),sphere(1,1,4),sphere(3,2,4),sphere(3,-1,5),sphere(2,-3,5),sphere(1,2,6),sphere(2,1,5)];
const panels=raw.map(x=>{let X=circ(x),G=gram(X);return {X,G,g:G[0][1]}});
panels.sort((a,b)=>{let d=pure(sub(a.g,b.g))[0];return d<0n?-1:d>0n?1:0});
let gramCases=0,defectCases=0,affineCases=0,constantCases=0;
for(let i=0;i<panels.length;i++)for(let j=i+1;j<panels.length;j++)for(let k=j+1;k<panels.length;k++){
 const [L,M,H]=[panels[i],panels[j],panels[k]];
 if(eq(L.g,M.g)||eq(M.g,H.g)||eq(det(...L.X),C(0))||eq(det(...M.X),C(0))||eq(det(...H.X),C(0)))continue;
 const t=div(sub(M.g,L.g),sub(H.g,L.g)),omt=sub(C(1),t);
 mxeq(M.G,madd(ms(L.G,omt),ms(H.G,t)),"actual positive Gram pencil");
 const D=msub(H.G,L.G);
 if(!ge(det(...D),C(0))||eq(det(...D),C(0)))throw Error("delta determinant");
 const v=[C(2,3),C(2,3),C(-1,3)];
 for(const P of [L,M,H])ck(norm(mv(P.X,v)),C(1),"nonvacuous mixed-sign affine chart");
 ck(dot(v,mv(D,v)),C(0),"actual affine null cone");
 affineCases++;
 // Same b on endpoints and middle would force all three unit solutions; exact examples test the obstruction.
 const b0=mv(tr(M.X),raw[0]),nL=solve(tr(L.X),b0),nH=solve(tr(H.X),b0);
 if(eq(norm(nL),C(1))&&eq(norm(nH),C(1)))throw Error("forbidden constant signed b");
 constantCases++;
 for(let z=0;z<3;z++){
   const n=[raw[z],raw[(z+3)%raw.length],raw[(z+6)%raw.length]];
   const b=[mv(tr(L.X),n[0]),mv(tr(M.X),n[1]),mv(tr(H.X),n[2])];
   const v=solve(M.G,b[1]);vex(mv(M.X,v),n[1],"middle coefficients");
   ck(dot(v,b[1]),C(1),"middle normalization");
   const e=vsub(b[1],vadd(vs(b[0],omt),vs(b[2],t)));
   const Rl=vsub(n[0],mv(L.X,v)),Rh=vsub(n[2],mv(H.X,v));
   const defect=add(mul(omt,norm(Rl)),mul(t,norm(Rh)));
   ck(defect,scale(dot(v,e),2),"exact Gram defect");
   const w=vsub(vsub(b[2],b[0]),mv(D,v));
   vex(w,vsub(mv(tr(H.X),Rh),mv(tr(L.X),Rl)),"projection difference identity");
   if(!ge(scale(defect,3),mul(mul(t,omt),norm(w))))throw Error("quantitative Gram defect");
   assertions++;defectCases++;
 }gramCases++;
}
// Actual non-Fourier mixed type4 physical pair from #1579: raw slopes
// A=( -1/2+i, 1,1), B=(-1-3i/2,2,2) with axial component1.
// Canonical rotation convention gate is Re(p_i conj(q_j) omega^(ij))=-1.
const I=scale(mul(add(scale(W,2),C(1)),sqrt3),1,3);
const source=[[C(1),C(-1,2),C(1)],[C(1),C(1),C(0)],[C(1),C(1),C(0)]];
const target=[[C(1),C(-1),C(-3,2)],[C(1),C(2),C(0)],[C(1),C(2),C(0)]];
function rot(n,z){
 const zz=mul(add(n[1],mul(I,n[2])),z);
 const re0=re(zz),im0=mul(scale(sub(zz,conj(zz)),1,2),neg(I));
 return [n[0],re0,im0];
}
function nz(v){return !eq(norm(v),C(0));}
const complexZ=n=>add(n[1],mul(I,n[2]));
function F(v){return sum([0,1,2].map(i=>prod([v[i][0],conj(complexZ(v[(i+1)%3])),complexZ(v[(i+2)%3])])));}
const imag=x=>mul(scale(sub(x,conj(x)),1,2),neg(I));
ck(F(source),C(0),"actual pair three harmonic constraints");
let pairRank=0,quarticControls=0,linearRankControls=0;
for(let j=0;j<3;j++){
 // target transport: source rotated by the same omega^(ij) convention in F_u
 const a=source.map((n,i)=>rot(n,wp(i*j)));
 const cs=[cr(a[0],a[1]),cr(a[0],a[2]),cr(a[1],a[2])];
 ck(det(...a),imag(mul(wp(j),F(source))),"literal determinant harmonic");
 if(!cs.some(nz))throw Error("actual pair rank <2");
 for(let k=0;k<3;k++){
   ck(dot(a[k],target[j]),C(0),"literal physical pair gate");
   vex(cr(cs[k],target[j]),[C(0),C(0),C(0)],"cross-product target line");
 }pairRank++;
}
// Test rank coefficient determinant with actual homeomorphic unit vector rows.
for(let i=0;i<raw.length;i++)for(let j=0;j<raw.length;j++){
 const a=raw[i],b=raw[j],t0=a[0],t1=b[0],z0=complexZ(a),z1=complexZ(b);
 const c=mul(t0,conj(z1)),d=mul(t1,z0);
 const e1=add(c,d),e2=mul(I,sub(c,d));
 const determinant=sub(mul(re(e1),imag(e2)),mul(imag(e1),re(e2)));
 ck(determinant,sub(pow(t0,2),pow(t1,2)),"transverse 2x2 rank determinant");linearRankControls++;
}
// Cross-product quartic equivalence for literal rank2 spans, including one vanishing cross product.
const zero=C(0),one=C(1),ex=[one,zero,zero],ey=[zero,one,zero],ez=[zero,zero,one];
const spans=[[ex,ey,ex],[ey,ez,ey],[ez,ex,ez]];
for(let i=0;i<3;i++)for(let j=0;j<3;j++){
 const a=spans[i],b=spans[j],p=[cr(a[0],a[1]),cr(a[0],a[2]),cr(a[1],a[2])],qv=[cr(b[0],b[1]),cr(b[0],b[2]),cr(b[1],b[2])];
 const pn=p.find(nz),qn=qv.find(nz);let truth=eq(dot(pn,qn),C(0)),all=true;
 for(const x of p)for(const y of qv)if(!eq(dot(x,y),C(0)))all=false;
 if(truth!==all)throw Error("all cross-products gate equivalence");assertions++;quarticControls++;
}
console.log(JSON.stringify({status:"PASS",assertions,actualGramPanels:gramCases,defectCases,affineCases,constantCases,literalPairRanks:pairRank,linearRankControls,quarticControls}));
