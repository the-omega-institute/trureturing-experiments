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

// Exact sign in the real subfield by certified algebraic intervals.
const tlo=q(1316074012952n,10n**12n),thi=q(1316074012953n,10n**12n),
 slo=q(1414213562373n,10n**12n),shi=q(1414213562374n,10n**12n);
function qpow(x,n){let y=q(1);while(n-->0)y=qm(y,x);return y;}
const qcmp=(x,y)=>{let n=qa(x,qn(y))[0];return n>0n?1:n<0n?-1:0};
if(qcmp(qpow(tlo,4),q(3))>=0||qcmp(qpow(thi,4),q(3))<=0||qcmp(qpow(slo,2),q(2))>=0||qcmp(qpow(shi,2),q(2))<=0)throw Error("embedding brackets");
function signReal(x){
 if(eq(x,C(0)))return 0;if(x.slice(8).some(v=>v[0]))throw Error("nonreal");
 let lo=q(0),hi=q(0);for(let i=0;i<8;i++)if(x[i][0]){
   const l=qm(qpow(tlo,i%4),qpow(slo,i>>2)),h=qm(qpow(thi,i%4),qpow(shi,i>>2)),c=x[i];
   lo=qa(lo,qm(c,c[0]>0n?l:h));hi=qa(hi,qm(c,c[0]>0n?h:l));
 }if(lo[0]>0n)return 1;if(hi[0]<0n)return -1;throw Error("ambiguous algebraic sign");
}
const absReal=x=>signReal(x)<0?neg(x):x;
const h=scale(sub(sqrt3,C(1)),1,2), ar=scale(add(T,mul(S,h)),1,2),br=scale(sub(T,mul(S,h)),1,2);
const p=oneComponent([scale(S,1,2),neg(br),ar]),r=oneComponent([scale(S,1,2),ar,neg(br)]);
const original=[p.A,r.A,p.C0,r.C0];
const tups=[original,[conj(original[2]),conj(original[0]),original[1],original[3]],[conj(original[1]),original[2],conj(original[0]),original[3]]];
const tupleMoment=v=>sub(add(abs2(v[0]),abs2(v[2])),add(abs2(v[1]),abs2(v[3])));
const coeffMoment=sum(original.map(abs2)),k=tups.map(tupleMoment);
const expected=[scale(add(add(sub(k[0],k[1]),k[2]),coeffMoment),1,4),
 scale(add(add(sub(k[1],k[0]),k[2]),coeffMoment),1,4),
 scale(add(sub(add(k[0],k[1]),k[2]),coeffMoment),1,4),
 scale(sub(sub(sub(coeffMoment,k[0]),k[1]),k[2]),1,4)];
for(let j=0;j<4;j++)ck(expected[j],abs2(original[j]),"Hadamard inverse");
let signPatterns=0,phaseBranches=0,phaseOrbitMatches=0,degenerateControls=0;
function modes(v){
 const [a,b,c,d]=v,U=mul(a,conj(c)),V0=mul(b,conj(d)),P=sub(U,V0),X=mul(U,conj(V0));
 return {U,V:V0,P,X};
}
function cyclicPhaseSet(){
 let set=new Set();for(let m=0;m<3;m++)for(let b=0;b<3;b++)for(let c=0;c<3;c++){
 const e=[m-b+c,m-b-c,-m-b+c,-m-b-c].map(i=>(i%3+3)%3);set.add(e.join(","));
 }if(set.size!==27)throw Error("cyclic map rank");return set;
}
const phaseSet=cyclicPhaseSet();
function verifyPanel(v){
 const cubes=v.map(z=>pow(z,3)),realparts=cubes.map(re),targetSum=sum(realparts),absParts=realparts.map(absReal);
 let good=new Map();
 for(let bits=0;bits<16;bits++){
  const a=absParts.map((x,i)=>bits>>i&1?neg(x):x);
  let positive=true;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(signReal(add(a[i],a[j]))<=0)positive=false;
  if(positive&&eq(sum(a),targetSum))good.set(JSON.stringify(a,(_,x)=>typeof x==="bigint"?x.toString():x),a);
  signPatterns++;
 }if(good.size!==1)throw Error("cube sign not unique");
 const {U,V,P,X}=modes(v),u2=abs2(U),v2=abs2(V),P2=abs2(P),p3=pow(P,3),Xcube=pow(X,3);
 const km=tupleMoment(v),mean=scale(add(C(1),km),1,2),tauTwice=imagTwice(cubes[0]);
 const ReP3=scale(sub(sub(pow(mean,3),scale(mul(mean,P2),3)),add(realparts[0],realparts[2])),1,2);
 ck(re(p3),ReP3,"full P^3 real from moments");ck(imagTwice(p3),tauTwice,"full P^3 imaginary");
 ck(re(X),scale(sub(add(u2,v2),P2),1,2),"X real from norm");
 ck(mul(mul(u2,v2),p3),add(sub(mul(mul(u2,v2),sub(pow(U,3),pow(V,3))),scale(mul(mul(v2,pow(U,3)),conj(X)),3)),scale(mul(mul(u2,pow(V,3)),X),3)),"linear residual identity");
 let survive=0;
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let l=0;l<3;l++)for(let m=0;m<3;m++){
   const e=[i,j,l,m],v1=v.map((z,k)=>mul(z,wp(e[k]))),c1=modes(v1);phaseBranches++;
   ck(pow(c1.X,3),Xcube,"candidate X cube");
   const yes=eq(abs2(c1.P),P2)&&eq(pow(c1.P,3),p3);
   if(yes){survive++;ck(c1.X,X,"unique X");if(!phaseSet.has(e.join(",")))throw Error("surviving phase not cyclic shift");phaseOrbitMatches++}
   else if(phaseSet.has(e.join(",")))throw Error("lost true shift");
 }if(survive!==27)throw Error("exactly one shift orbit");
 const x=[0,1,2].map(m=>sub(mean,scale(re(mul(P,wp(2*m))),2)));
 const L=[0,1,2].map(m=>add(mul(v[0],wp(m)),mul(v[2],wp(-m))));
 const M=[0,1,2].map(m=>add(mul(v[1],wp(m)),mul(v[3],wp(-m))));
 ck(prod(L),prod(x),"positive reconstruction L product");
 ck(prod(M),prod(x.map(z=>sub(C(1),z))),"positive reconstruction M product");
 ck(conj(mul(L[1],L[2])),mul(x[0],L[0]),"actual alpha quotient closure");
 ck(conj(mul(M[1],M[2])),mul(sub(C(1),x[0]),M[0]),"actual beta quotient closure");
 for(let m=0;m<3;m++){
  if(signReal(x[m])<=0||signReal(sub(C(1),x[m]))<=0)throw Error("non-full support");
  ck(abs2(L[m]),mul(x[(m+1)%3],x[(m+2)%3]),"actual alpha norm reconstruction");
  ck(abs2(M[m]),mul(sub(C(1),x[(m+1)%3]),sub(C(1),x[(m+2)%3])),"actual beta norm reconstruction");
 }
}
for(const v of tups)verifyPanel(v);
// Degenerate cosine tie controls, pure exact algebra for arbitrary nonzero U, no claim these are actual triples.
for(let a=1;a<=8;a++)for(let b=1;b<=8;b++){
 let U=add(C(a,10),scale(W,b,17));for(let j=1;j<=2;j++){
  const V0=neg(mul(U,wp(j))),X=mul(U,conj(V0)),P=sub(U,V0);
  ck(pow(V0,3),neg(pow(U,3)),"degenerate opposite cubes");ck(re(X),scale(abs2(U),1,2),"degenerate cosine tie");
  ck(pow(P,3),neg(pow(U,3)),"degenerate P cube reversed");
  degenerateControls++;
 }
}
// Exact cycle rank of K4,4 minus diagonal. Every normalized mean table with only the previous
// independent local means can be arbitrary; additive representation imposes five linear constraints.
const edges=[];for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j)edges.push([i,j]);
const rect=[];for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){
 const [c,d]=[0,1,2,3].filter(z=>z!==a&&z!==b);
 rect.push(edges.map(([i,j])=>q(i===a&&j===c||i===b&&j===d?1:i===a&&j===d||i===b&&j===c?-1:0)));
}
function rank(mat){let v=mat.map(r=>r.map(x=>x.slice())),r=0;for(let j=0;j<v[0].length&&r<v.length;j++){
 let h=r;while(h<v.length&&!v[h][j][0])h++;if(h===v.length)continue;[v[h],v[r]]=[v[r],v[h]];
 let p=v[r][j];v[r]=v[r].map(x=>qm(x,q(p[1],p[0])));for(let k=0;k<v.length;k++)if(k!==r){let x=v[k][j];v[k]=v[k].map((u,l)=>qa(u,qn(qm(x,v[r][l]))))}r++;
 }return r;}
const rectRank=rank(rect);if(rectRank!==5)throw Error("rectangle cycle rank");
let cycles=0,variancePanels=0;
for(let i=1;i<=12;i++)for(let j=1;j<=12;j++){
 let a=C(i,17),b=C(j,19),v=[C(0),a,add(a,b)],mean=scale(sum(v),1,3);
 const var0=sum(v.map(x=>pow(sub(x,mean),2))),delta=absReal(V(v));
 ck(var0,scale(sum([pow(a,2),mul(a,b),pow(b,2)]),2,3),"shape variance");
 // Cube equality, avoids fractional powers of delta.
 ck(mul(pow(var0,3),prod([pow(a,2),pow(b,2),pow(add(a,b),2)])),scale(mul(pow(sum([pow(a,2),mul(a,b),pow(b,2)]),3),pow(delta,2)),8,27),"normalized shape variance cube");
 ck(delta,mul(mul(a,b),add(a,b)),"shape signed magnitude");
 variancePanels++;
}
for(let q0=0;q0<16;q0++){
 let row=[0,1,2,3].map(i=>q((i+1)*(q0+1),7)),face=[0,1,2,3].map(i=>q((i+2)*(q0-3),11));
 let K=edges.map(([i,j])=>qa(row[i],face[j]));
 for(const v of rect){let x=q(0);for(let i=0;i<v.length;i++)x=qa(x,qm(v[i],K[i]));if(x[0])throw Error("rectangle");assertions++;cycles++}
}
// All sign-pattern admissibility cases including one negative, zero and tied minima.
let signControls=0;
for(let a=0;a<=3;a++)for(let b=0;b<=3;b++)for(let c=0;c<=3;c++)for(let d=0;d<=3;d++){
 let z=[a,b,c,d],groups=new Map();
 for(let bits=0;bits<16;bits++){
  let v=z.map((x,i)=>bits>>i&1?-x:x),positive=true;
  for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(v[i]+v[j]<=0)positive=false;
  if(!positive)continue;
  let s=v.reduce((x,y)=>x+y,0),key=v.join(",");
  if(groups.has(s)&&groups.get(s)!==key)throw Error("same total admits two cube signs");
  groups.set(s,key);signControls++;
 }
 assertions++;
}
// Global phase gate: actual two full-support MU triples sharing I,F, with
// q row/column Fourier shifts and unit relative phase. No assumed fourth MU.
let globalGatePanels=0,globalGateRows=0,orderAlignments=0,shiftChecks=0;
const pa=[scale(S,1,2),neg(br),ar],pb=[scale(S,1,2),ar,neg(br)];
const imaginaryUnit=scale(mul(add(scale(W,2),C(1)),sqrt3),1,3);
ck(pow(imaginaryUnit,2),C(-1),"exact imaginary unit");
function profile(tuple){const km=tupleMoment(tuple),P=modes(tuple).P,mean=scale(add(C(1),km),1,2);return [0,1,2].map(i=>sub(mean,scale(re(mul(P,wp(2*i))),2)))}
for(let m=0;m<3;m++)for(let b=0;b<3;b++)for(let c=0;c<3;c++){
 const e=[m-b+c,m-b-c,-m-b+c,-m-b-c],v=original.map((z,i)=>mul(z,wp(e[i])));
 const vs=[v,[conj(v[2]),conj(v[0]),v[1],v[3]],[conj(v[1]),v[2],conj(v[0]),v[3]]];
 const shifts=[m,b,c];
 for(let i=0;i<3;i++){let x=profile(tups[i]),y=profile(vs[i]);for(let j=0;j<3;j++){ck(y[j],x[(j+shifts[i])%3],"only own label shift permutes anchor profile");shiftChecks++}}
}
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
function parity(v){let n=0;for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)if(v[i]>v[j])n++;return n%2;}
for(const a of perms)for(const b of perms){let n=0;for(let s=0;s<3;s++)if(a.every((z,i)=>z===b[(i+s)%3]))n++;if(n!==(parity(a)===parity(b)?1:0))throw Error("distinct profile cyclic alignment");assertions++;orderAlignments++}
for(let u=0;u<3;u++)for(let v=0;v<3;v++){
 const qa0=pa.map((z,i)=>mul(z,wp((v-u)*i))),qb0=pb.map((z,i)=>mul(z,wp((-u-v)*i)));
 ck(sum(cyc(qa0)),C(0),"second actual triple alpha autocorr");ck(sum(cyc(qb0)),C(0),"second actual triple beta autocorr");
 for(let n=-4;n<=4;n++){
   const l=add(C(25-n*n,25+n*n),scale(imaginaryUnit,10*n,25+n*n)),z=pow(l,2);
   ck(abs2(l),C(1),"exact unit relative phase");
   for(let m=0;m<3;m++){
     const [a,b,c,d]=[pa[m],pb[m],qa0[m],qb0[m]];
     const targetAlpha=add(prod([conj(a),l,c]),prod([b,conj(l),conj(d)]));
     const targetBeta=sub(prod([conj(a),l,d]),prod([b,conj(l),conj(c)]));
     const multiplier=prod([conj(mul(a,b)),c,d]);
     if(eq(multiplier,C(0)))throw Error("full-support line gate vanished");
     const formula=add(add(abs2(mul(conj(a),c)),abs2(mul(b,conj(d)))),scale(re(mul(z,multiplier)),2));
     ck(abs2(targetAlpha),formula,"literal quaternion phase gate");
     ck(add(abs2(targetAlpha),abs2(targetBeta)),C(1),"relative quaternion unit");globalGateRows++;
   }globalGatePanels++;
 }
}
console.log(JSON.stringify({status:"PASS",assertions,actualIndependentTriple:1,threeAnchors:3,signPatterns,phaseBranches,phaseOrbitMatches,degenerateControls,rectRank,cycles,variancePanels,signControls,globalGatePanels,globalGateRows,orderAlignments,shiftChecks}));
