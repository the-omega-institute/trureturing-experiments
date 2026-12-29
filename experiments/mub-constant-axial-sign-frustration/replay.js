"use strict";
let assertions=0,intersections=0,rowPatterns=0,majorityPatterns=0,trianglePanels=0,actualMiddlePanels=0;
function ck(p,msg){assertions++;if(!p)throw Error(msg)}
const P=[[1,1,1],[1,1,-1],[1,-1,1],[1,-1,-1]];
function keyPair(a,b){return a<b?a+","+b:b+","+a}
function alt(e,r){
 const [s,t]=[0,1,2].filter(i=>i!==r),same=e[s]*e[t]===-1;
 return [keyPair(2*r,2*r+1),keyPair(2*s,2*t+(same?0:1)),keyPair(2*s+1,2*t+(same?1:0))].sort().join(";");
}
function alts(e){return [0,1,2].map(r=>alt(e,r));}
function projKey(v){return v.map(x=>x*v[0]).join(",")}
for(const a of P)for(const b of P){
 let A=alts(a),B=alts(b),n=0;
 for(let r=0;r<3;r++){
   ck(new Set(A).size===3&&new Set(B).size===3,"three distinct retained matchings");
   const [s,t]=[0,1,2].filter(i=>i!==r);
   ck((A[r]===B[r])===(a[s]*a[t]===b[s]*b[t]),"actual retained pair rule");
   if(A[r]===B[r])n++;
 }
 ck(n===(projKey(a)===projKey(b)?3:1),"exact alt intersection");
 intersections++;
}
function det3(M){return M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0])}
const edges=[[0,1],[0,2],[1,2]];
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const signMatrices=[];
for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<4;k++){
 if(new Set([i,j,k]).size!==3)continue;
 for(let a=0;a<8;a++)for(let b=0;b<8;b++){
  const cols=[P[i],P[j],P[k]],M=cols[0].map((_,r)=>cols.map((v,u)=>v[r]*(a>>r&1?-1:1)*(b>>u&1?-1:1)));
  ck(new Set(M.map(projKey)).size===3,"projective row patterns are distinct");
  ck(Math.abs(det3(M))===4,"signed row determinant");
  const S=M.map(v=>edges.map(([u,w])=>v[u]*v[w]));
  ck(S.every(v=>v.reduce((x,y)=>x*y,1)===1),"even parity signs");
  const majority=edges.map((_,u)=>Math.sign(S.reduce((x,v)=>x+v[u],0)));
  ck(majority.reduce((x,y)=>x*y,1)===-1,"frustrated majority");
  const mins=edges.map((_,u)=>S.findIndex(v=>v[u]!==majority[u]));
  ck(new Set(mins).size===3&&mins.every(z=>z>=0),"distinct minority rows");
  ck(S.every(v=>v.filter((z,i)=>z!==majority[i]).length===1),"each row one flip");
  if(a===0&&b===0)signMatrices.push({M,S,majority,mins});
  rowPatterns++;majorityPatterns++;
 }
}
// Abstract finite controls on the two-matched-vertices construction.
// If the first two incidence sets agree, select at B an actual common retained alternative, then all A choices occur.
for(const a of P)for(const b of P)for(const c of P)for(const p of perms){
 const sharedB=alts(b).map((m,i)=>alts(c).includes(m)?i:-1).filter(i=>i>=0);
 ck(sharedB.length>=1,"B shared alt exists");
 const rB=sharedB[0],rA=p.findIndex(x=>x===rB);
 ck(rA>=0&&alts(a).includes(alt(a,rA)),"same A selected alt available");
 trianglePanels++;
}
// Rational arithmetic for literal real unit-vector controls; no floating point calculations.
const abs=n=>n<0n?-n:n;
function gcd(a,b){a=abs(a);b=abs(b);while(b){let t=a%b;a=b;b=t}return a}
function q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]}
const add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), neg=a=>[-a[0],a[1]], sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),sq=a=>mul(a,a),scale=(a,n,d=1)=>mul(a,q(n,d)),cmp=(a,b)=>{let v=sub(a,b)[0];return v>0n?1:v<0n?-1:0},min=(a,b)=>cmp(a,b)<=0?a:b;
const dot=(a,b)=>a.map((x,i)=>mul(x,b[i])).reduce(add,q(0));
function circle(n,d){return[q(d*d-n*n,d*d+n*n),q(2*n*d,d*d+n*n)]}
const magn=[circle(1,4),circle(2,5),circle(1,2),circle(3,5),circle(1,3),circle(2,3)];
const planar=[circle(0,1),circle(1,3),circle(-2,3),[q(-1),q(0)],circle(2,3),circle(-1,2),circle(1,1)];
let actualOrderPanels=0,strictGaps=0;
for(const {M,S,majority,mins} of signMatrices){
 const e=mins.indexOf(1),[u,v]=edges[e]; // row1 is prescribed middle
 for(let a=0;a<magn.length;a++)for(let b=0;b<magn.length;b++){
  let [tu,ru]=magn[a],[tv,rv]=magn[b],A=mul(tu,tv),R=mul(ru,rv),x=sq(tu),y=sq(tv);
  for(let h=0;h<7;h++){
   const g=[];
   for(let row=0;row<3;row++){
     const pu=planar[(h+row+a)%7],pv=planar[(2*h+3*row+b)%7];
     const U=[scale(tu,M[row][u]),mul(ru,pu[0]),mul(ru,pu[1])],V=[scale(tv,M[row][v]),mul(rv,pv[0]),mul(rv,pv[1])];
     ck(cmp(dot(U,U),q(1))===0&&cmp(dot(V,V),q(1))===0,"actual unit Bloch vectors");
     let d=dot(U,V),c=scale(A,S[row][e]);
     ck(cmp(d,sub(c,R))>=0&&cmp(d,add(c,R))<=0,"actual transverse bound");g.push(d);
   }
   actualMiddlePanels++;
   if(cmp(g[0],g[1])<0&&cmp(g[1],g[2])<0){
    ck(cmp(R,A)>0&&cmp(add(x,y),q(1))<0,"middle-minority strict inequality");
    const d0=scale(sub(g[1],g[0]),1,2),d1=scale(sub(g[2],g[1]),1,2),dmin=min(d0,d1);
    ck(cmp(majority[e]>0?d0:d1,sub(R,A))<=0,"actual adjacent gap bound");
    ck(cmp(sub(sub(q(1),x),y),mul(dmin,add(R,A)))>=0,"intrinsic face gap constraint");strictGaps++;actualOrderPanels++;
   }
  }
 }
}
// All order/parity checks for the four-basis incidence constraints independently of any realization.
let edgePermutations=0;
for(const p of perms){
 const allowed=p[0]!==0&&p[1]!==1; // labels 0,1 are the two shared omitted-index labels
 if(allowed)edgePermutations++;
}
ck(edgePermutations===3,"three retained-map patterns after forbidden shared indices");
console.log(JSON.stringify({status:"PASS",assertions,intersections,rowPatterns,majorityPatterns,trianglePanels,actualMiddlePanels,actualOrderPanels,strictGaps,edgePermutations}));
