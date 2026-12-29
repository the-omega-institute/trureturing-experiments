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



// Exact quaternion split complex multiplication and literal physical dot gates.
const I=scale(mul(add(scale(W,2),C(1)),sqrt3),1,3);
const im=x=>mul(scale(sub(x,conj(x)),1,2),neg(I));
const qm2=(a,b)=>[sub(mul(a[0],b[0]),mul(a[1],conj(b[1]))),add(mul(a[0],b[1]),mul(a[1],conj(b[0])))];
const qc2=a=>[conj(a[0]),neg(a[1])];
const qcomp=a=>[re(a[0]),im(a[0]),re(a[1]),im(a[1])];
const dot4=(a,b)=>sum(a.map((x,i)=>mul(x,b[i])));
const pow2=x=>pow(x,2);
function unit(n,d){return add(C(d*d-n*n,d*d+n*n),scale(I,2*n*d,d*d+n*n));}
function pure(x){if(x.slice(1).some(v=>v[0]))throw Error("not rational");return x[0]}
function div(a,b){let x=pure(a),y=pure(b);return C(x[0]*y[1],x[1]*y[0]);}
const cyc0=v=>sum(v.map((z,i)=>mul(conj(z),v[(i+1)%3])));
let rotorPanels=0,closurePanels=0,gatePanels=0,denominatorPanels=0;
for(let n=1;n<=6;n++)for(let d=15;d<=18;d++){
 const rotorPhase=unit(n,d),c0=re(rotorPhase),s0=im(rotorPhase),t=sub(pow2(c0),pow2(s0)),C0=scale(mul(c0,s0),2),k=pow2(t);
 const R=[c0,mul(I,s0)];
 ck(add(pow2(t),pow2(C0)),C(1),"equal rotor unit");
 for(let j=-5;j<=5;j++){
  const z=unit(j,7),cs=re(z),sn=im(z);
  const a=qm2(qm2(R,[z,C(0)]),qc2(R));
  const b=qm2(qm2(R,[C(0),z]),qc2(R));
  ck(a[0],add(cs,mul(I,mul(t,sn))),"complex row alpha");
  ck(a[1],mul(C0,sn),"complex row beta");
  ck(b[0],neg(mul(I,mul(C0,cs))),"minority row alpha");
  ck(b[1],add(mul(t,cs),mul(I,sn)),"minority row beta");rotorPanels++;
 }
 for(let n1=-2;n1<=3;n1++)for(let n2=1;n2<=3;n2++){
  const psi=unit(n1,5),theta=unit(n2,7),P=re(psi),Q=im(psi),c=re(theta),sn=im(theta);
  const z1=mul(psi,theta),z2=mul(psi,conj(theta));
  const row1=qm2(qm2(R,[z1,C(0)]),qc2(R)),row2=qm2(qm2(R,[z2,C(0)]),qc2(R));
  const row0=qm2(qm2(R,[C(0),C(1)]),qc2(R));
  const al=[mul(W,row0[0]),row1[0],row2[0]],be=[row0[1],row1[1],row2[1]];
  const aa=cyc0(al),bb=cyc0(be);
  ck(im(bb),C(0),"opposite chirp beta imaginary");
  ck(im(aa),scale(mul(sn,sub(scale(mul(C0,add(Q,prod([sqrt3,t,P]))),1,2),mul(t,c))),2),"opposite alpha imaginary closure formula");
  ck(add(re(aa),re(bb)),add(sub(scale(pow2(c),2),C(1)),prod([C0,c,add(mul(sqrt3,P),scale(mul(t,Q),3))])),"opposite sum real closure");
  ck(re(bb),add(mul(pow2(C0),sub(add(pow2(Q),pow2(c)),C(1))),scale(prod([t,C0,Q,c]),2)),"opposite beta real closure");
  // Equal chirp case with minority phase z0=1 checks alpha imaginary and sum real beta contribution in general.
  const rawAlpha=[row0[0],row1[0],row2[0]],rawBeta=[mul(W,row0[1]),row1[1],row2[1]];
  const ae=cyc0(rawAlpha),be0=cyc0(rawBeta);
  ck(im(ae),scale(mul(sn,sub(neg(mul(C0,Q)),mul(t,c))),2),"equal alpha imaginary");
  ck(im(be0),mul(sub(re(row2[1]),re(row1[1])),im(rawBeta[0])),"equal beta imaginary");
  closurePanels++;
  // Actual overlap 00 before the common alpha phase stripping.
  const rawg=[sum([row0[0],mul(wp(2),row1[0]),mul(wp(2),row2[0])]),sum(be)];
  const A=re(rawg[0]),B=im(rawg[0]),b=re(rawg[1]),qt=div(scale(t,2),C0);
  ck(im(rawg[1]),C(0),"actual overlap beta real");
  const nB=[I,mul(qt,W)],nC=[I,mul(qt,wp(2))];
  const f=dot4(qcomp(nB),qcomp(qm2(qm2(rawg,nC),qc2(rawg))));
  const ff=sum([mul(pow2(A),sub(C(1),scale(pow2(qt),1,2))),mul(pow2(B),add(C(1),scale(pow2(qt),1,2))),neg(prod([sqrt3,A,B,pow2(qt)])),scale(prod([sqrt3,A,b,qt]),-2),scale(prod([B,b,qt]),-2),mul(pow2(b),sub(pow2(qt),C(1)))]);
  ck(f,ff,"literal B0 C0 quaternion physical gate formula");gatePanels++;
 }
 // Rational samples of complete denominator clearing, independent of the root hypothesis.
 const R0=add(sub(scale(pow2(k),3),scale(k,2)),C(3)),S0=add(add(scale(pow2(k),9),scale(k,2)),C(1));
 const T0=add(mul(sub(C(1),k),pow2(S0)),prod([k,R0,add(R0,scale(S0,2))]));
 const U1=prod([sub(C(1),k),S0,sub(mul(R0,add(C(1),scale(k,3))),scale(S0,2))]);
 const V0=mul(sub(C(1),k),add(T0,mul(S0,sub(scale(S0,2),mul(R0,sub(C(1),k))))));
 const W0=add(T0,scale(prod([sub(C(1),k),S0,R0]),2));
 const A=mul(div(U1,mul(C0,T0)),scale(sqrt3,1,3)),B=neg(div(V0,mul(C0,T0))),b=div(mul(t,W0),T0),qt=div(scale(t,2),C0);
 const f=sum([mul(pow2(A),sub(C(1),scale(pow2(qt),1,2))),mul(pow2(B),add(C(1),scale(pow2(qt),1,2))),neg(prod([sqrt3,A,B,pow2(qt)])),scale(prod([sqrt3,A,b,qt]),-2),scale(prod([B,b,qt]),-2),mul(pow2(b),sub(pow2(qt),C(1)))]);
 const N=sum([mul(sub(C(1),scale(k,3)),pow2(U1)),scale(mul(add(C(1),k),pow2(V0)),3),scale(prod([k,U1,V0]),12),scale(prod([k,sub(C(1),k),U1,W0]),-12),scale(prod([k,sub(C(1),k),V0,W0]),12),scale(prod([k,sub(C(1),k),sub(scale(k,5),C(1)),pow2(W0)]),3)]);
 ck(N,scale(prod([pow2(sub(C(1),k)),pow2(T0),f]),3),"exact cleared gate polynomial");denominatorPanels++;
}
// Independent rational polynomial elimination, no symbolic or numerical backend.
const P0=[q(0)],P1=[q(1)],K=[q(0),q(1)];
function pa(a,b){let c=Array.from({length:Math.max(a.length,b.length)},(_,i)=>qa(a[i]||q(0),b[i]||q(0)));while(c.length>1&&!c[c.length-1][0])c.pop();return c}
const ps=(a,n,d=1)=>a.map(x=>qm(x,q(n,d))),pn=a=>ps(a,-1),pd=(a,b)=>pa(a,pn(b));
function pm(a,b){let c=Array.from({length:a.length+b.length-1},()=>q(0));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=qa(c[i+j],qm(a[i],b[j]));while(c.length>1&&!c[c.length-1][0])c.pop();return c}
const pp=(a,n)=>{let c=P1;while(n-->0)c=pm(c,a);return c},pmt=(...xs)=>xs.reduce(pm,P1),pas=(...xs)=>xs.reduce(pa,P0);
const pe=(a,b)=>a.length===b.length&&a.every((x,i)=>x[0]===b[i][0]&&x[1]===b[i][1]);
const R0=pas(ps(pp(K,2),3),ps(K,-2),ps(P1,3)),S0=pas(ps(pp(K,2),9),ps(K,2),P1);
const cubic=pas(ps(pp(K,3),9),ps(K,-3),ps(P1,-2));
const eliminant=pas(pp(R0,2),pn(pmt(pas(ps(P1,4),ps(K,6)),R0,S0)),pmt(pas(P1,ps(K,3)),pp(S0,2)));
if(!pe(eliminant,pm(pas(ps(pp(K,2),9),ps(K,18),P1),cubic)))throw Error("exact cubic eliminant");assertions++;
const omt=pd(P1,K),T0=pas(pmt(omt,pp(S0,2)),pmt(K,R0,pas(R0,ps(S0,2))));
const U1=pmt(omt,S0,pd(pm(R0,pas(P1,ps(K,3))),ps(S0,2)));
const V0=pm(omt,pas(T0,pm(S0,pd(ps(S0,2),pm(R0,omt)))));
const W0=pas(T0,ps(pmt(omt,S0,R0),2));
const N=pas(pm(pd(P1,ps(K,3)),pp(U1,2)),ps(pm(pas(P1,K),pp(V0,2)),3),ps(pmt(K,U1,V0),12),ps(pmt(K,omt,U1,W0),-12),ps(pmt(K,omt,V0,W0),12),ps(pmt(K,omt,pd(ps(K,5),P1),pp(W0,2)),3));
function rem(a){let v=a.map(z=>z.slice());for(let i=v.length-1;i>=3;i--){let c=v[i];v[i-2]=qa(v[i-2],qm(c,q(1,3)));v[i-3]=qa(v[i-3],qm(c,q(2,9)));}return v.slice(0,3)}
const remainder=rem(N);
if(!pe(remainder,[q(19003,27),q(361126,27),q(452787,27)]))throw Error("positive exact gate remainder "+JSON.stringify(remainder,(_,v)=>typeof v==="bigint"?v.toString():v));assertions++;
console.log(JSON.stringify({status:"PASS",assertions,rotorPanels,closurePanels,gatePanels,denominatorPanels,exactEliminant:true,positiveGatePolynomialRemainder:true}));
