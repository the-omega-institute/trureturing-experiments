
"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b){let c=a%b;a=b;b=c}return a}
function F(n,d=1n){n=BigInt(n);d=BigInt(d);assert(d!==0n,"zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]}
const add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),sub=(x,y)=>F(x[0]*y[1]-y[0]*x[1],x[1]*y[1]),mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]),div=(x,y)=>F(x[0]*y[1],x[1]*y[0]);
const cmp=(x,y)=>x[0]*y[1]<y[0]*x[1]?-1:x[0]*y[1]>y[0]*x[1]?1:0;
const eq=(x,y)=>cmp(x,y)===0,zero=()=>F(0n),isInt=x=>x[1]===1n;
function floor(x){let q=x[0]/x[1];return x[0]<0n&&x[0]%x[1]!==0n?q-1n:q}
const fsum=xs=>xs.reduce(add,zero());
const zsum=xs=>xs.reduce((a,b)=>a+b,0n);
const range=n=>Array.from({length:n},(_,i)=>i);
function* comb(n,k,lo=0,p=[]){if(k===0){yield p;return}for(let i=lo;i<=n-k;i++)yield*comb(n,k-1,i+1,p.concat(i))}
function transpose(A){return range(A[0].length).map(i=>A.map(row=>row[i]))}
function determinant(A){const n=A.length;if(n===0)return 1n;if(n===1)return A[0][0];return zsum(A[0].map((v,j)=>(j%2?-v:v)*determinant(A.slice(1).map(row=>row.filter((_,i)=>i!==j)))))}
function solve(A,b){let n=A.length,M=A.map((row,i)=>row.map(x=>Array.isArray(x)?x:F(x)).concat([Array.isArray(b[i])?b[i]:F(b[i])]));
 for(let j=0;j<n;j++){let p=M.findIndex((row,i)=>i>=j&&row[j][0]!==0n);if(p<0)return null;[M[j],M[p]]=[M[p],M[j]];let v=M[j][j];M[j]=M[j].map(x=>div(x,v));for(let i=0;i<n;i++)if(i!==j){let c=M[i][j];if(c[0])M[i]=M[i].map((x,k)=>sub(x,mul(c,M[j][k])))}}
 return M.map(row=>row[n])}
function dotInt(D,x){return range(D[0].length).map(i=>zsum(D.map((v,j)=>v[i]*x[j])))}
function dotRat(D,x){return range(D[0].length).map(i=>fsum(D.map((v,j)=>mul(F(v[i]),x[j]))))}
const veq=(a,b)=>a.every((x,i)=>x===b[i]);
const rveq=(a,b)=>a.every((x,i)=>eq(x,b[i]));
let seed=913731;function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
let counters={cases:0,delta1:0,nontrivial:0,cosets:0,chainGenerators:0,lpVertices:0,halfActive:0,cramerActive:0,tightVertices:0,correctionNonzero:0,connectedSharp:0};
function basis(D,r){let best=0n,ids=null;
 for(let I of comb(D.length,r)){let det=abs(determinant(transpose(I.map(i=>D[i]))));if(det>best){best=det;ids=I}}
 assert(best>0n,"rank");return [ids,best]}
function slackLP(D,y,U,S,r){let n=D.length,base=transpose(D).map(row=>row.concat([0n])),b0=y.slice(),constraints=[];
 for(let j=0;j<n;j++){let lo=range(n+1).map(()=>0n),hi=lo.slice();lo[j]=1n;lo[n]=-S[j];hi[j]=1n;hi[n]=S[j];constraints.push([lo,0n],[hi,U[j]])}
 let t=range(n+1).map(()=>0n);t[n]=1n;constraints.push([t,0n]);
 let best=null;
 for(let I of comb(constraints.length,n+1-r)){let w=solve(base.concat(I.map(i=>constraints[i][0])),b0.concat(I.map(i=>constraints[i][1])));if(!w||cmp(w[n],zero())<0)continue;
 if(!range(n).every(j=>cmp(w[j],mul(w[n],F(S[j])))>=0&&cmp(w[j],sub(F(U[j]),mul(w[n],F(S[j]))))<=0))continue;
 counters.lpVertices++;if(!best||cmp(w[n],best[n])>0)best=w}
 assert(best&&cmp(best[n],zero())>0,"positive slack LP");return best}
function tightVertex(D,y,lo,hi,r){let n=D.length;
 for(let I of comb(n,r)){let B=transpose(I.map(i=>D[i]));if(determinant(B)===0n)continue;let J=range(n).filter(i=>!I.includes(i));
 for(let mask=0;mask<(1<<J.length);mask++){let x=range(n).map(()=>zero()),z=range(n).map(()=>0n);for(let j=0;j<J.length;j++){let i=J[j];z[i]=(mask>>j&1)?hi[i]:lo[i];x[i]=F(z[i])}
  let dz=dotInt(D,z),w=solve(B,y.map((v,i)=>v-dz[i]));if(!w)continue;
  for(let j=0;j<r;j++)x[I[j]]=w[j];
  if(range(n).every(i=>cmp(x[i],F(lo[i]))>=0&&cmp(x[i],F(hi[i]))<=0)){counters.tightVertices++;return x}
 }}
 throw Error("no tight vertex");
}
function run(D,U,p,r){let n=D.length,Y=dotRat(D,p);assert(Y.every(isInt),"target integral");let y=Y.map(v=>v[0]);assert(p.every((v,i)=>cmp(v,zero())>0&&cmp(v,F(U[i]))<0),"strict witness");
 let [BI,delta]=basis(D,r),B=transpose(BI.map(i=>D[i]));
 assert(delta<300n,"test size");
 const coord=v=>solve(B,v),key=v=>coord(v).map(x=>sub(x,F(floor(x))).join("/")).join("|");
 assert(D.every(d=>coord(d).every(x=>cmp(x,F(-1n))>=0&&cmp(x,F(1n))<=0)),"max det coordinates");
 counters.cases++;
 if(delta===1n){let x=tightVertex(D,y,range(n).map(()=>0n),U,r);assert(x.every(isInt),"unimodular vertex");counters.delta1++;return}
 counters.nontrivial++;
 let reps=new Map([[key(range(r).map(()=>0n)),{v:range(r).map(()=>0n),c:range(n).map(()=>0n)}]]),S=range(n).map(()=>0n),H=0n,prod=1n;
 while(BigInt(reps.size)<delta){let j=range(n).find(j=>!reps.has(key(D[j])));assert(j!==undefined&&!BI.includes(j),"missing quotient generator");
 let q=1n;while(!reps.has(key(D[j].map(z=>q*z))))q++;
 assert(q>=2n,"strict subgroup growth");let old=reps,next=new Map();for(let {v,c} of old.values())for(let k=0n;k<q;k++){let vv=v.map((z,i)=>z+k*D[j][i]),cc=c.slice();cc[j]=k;let kk=key(vv);assert(!next.has(kk),"distinct mixed radix");next.set(kk,{v:vv,c:cc})}
 assert(next.size===old.size*Number(q),"subgroup index");reps=next;H+=q-1n;S[j]=q-1n;prod*=q;counters.chainGenerators++;
 }
 assert(prod===delta&&H<=delta-1n,"mixed radix budget");counters.cosets+=reps.size;
 let SB=BigInt(r)+H-1n;for(let i of BI)S[i]=SB;
 let ST=zsum(S);assert(ST===BigInt(r)*(BigInt(r)-1n)+(BigInt(r)+1n)*H,"weighted slack sum");
 let T=delta*ST,tv=slackLP(D,y,U,S,r),lambda=tv[n];
 assert(cmp(lambda,F(1n,T))>=0,"uniform slack bound");
 let loActive=[],hiActive=[],free=[];
 for(let j=0;j<n;j++){let l=eq(tv[j],mul(lambda,F(S[j]))),h=eq(tv[j],sub(F(U[j]),mul(lambda,F(S[j]))));if(l)loActive.push(j);if(h)hiActive.push(j);if(!l&&!h)free.push(j)}
 if(loActive.some(i=>hiActive.includes(i))){counters.halfActive++;let i=loActive.find(i=>hiActive.includes(i));assert(S[i]>0n&&eq(lambda,F(U[i],2n*S[i])),"double active");}
 else{
  counters.cramerActive++;let v=range(r).map(i=>zsum(loActive.map(j=>S[j]*D[j][i]))-zsum(hiActive.map(j=>S[j]*D[j][i])));
  let cols=free.map(j=>D[j]).concat([v]),det=0n,complete=null;
  assert(cols.length<=r,"slack rank");
  for(let I of comb(n,r-cols.length)){let C=cols.concat(I.map(i=>D[i])),dd=determinant(transpose(C));if(dd!==0n){det=abs(dd);complete=C;break}}
  assert(complete!==null&&det<=delta*ST,"Cramer determinant");
  let rhs=y.map((z,i)=>z-zsum(hiActive.map(j=>U[j]*D[j][i]))),w=solve(transpose(complete),rhs);
  assert(eq(w[free.length],lambda)&&w.slice(cols.length).every(z=>eq(z,zero())),"Cramer slack recovery");
 }
 let m=T+BigInt(rand(3)),lo=S.slice(),hi=U.map((u,i)=>m*u-S[i]);
 assert(hi.every((h,i)=>h>=lo[i])&&cmp(mul(lambda,F(m)),F(1n))>=0,"tight feasibility");
 let x=tightVertex(D,y.map(v=>m*v),lo,hi,r),xb=x.map(floor);
 assert(x.filter(v=>!isInt(v)).length<=r,"fractional vertex");
 let dx=dotInt(D,xb),rho=y.map((v,i)=>m*v-dx[i]),rhoB=coord(rho);
 assert(rhoB.every(z=>cmp(z,F(-r))>0&&cmp(z,F(r))<0),"strict residual B norms");
 let rep=reps.get(key(rho));assert(rep!==undefined,"quotient lift");
 let w=coord(rho.map((v,i)=>v-rep.v[i]));assert(w.every(isInt),"integer basis residual");
 let corr=rep.c.slice();for(let i=0;i<r;i++)corr[BI[i]]+=w[i][0];
 assert(corr.every((v,i)=>abs(v)<=S[i]),"coordinate correction budgets");
 let xf=xb.map((v,i)=>v+corr[i]);assert(xf.every((v,i)=>0n<=v&&v<=m*U[i]),"bounded exact lift");
 assert(veq(dotInt(D,xf),y.map(v=>m*v)),"actual integer target");
 if(corr.some(x=>x!==0n))counters.correctionNonzero++;
}
for(let z=0;z<90;z++){
 let r=2+z%2,n=r+1+rand(3),D=range(r).map(j=>range(r).map(i=>i===j?1n:0n));
 for(let j=r;j<n;j++){let v=range(r).map(()=>BigInt(rand(5)-2));if(v.every(x=>x===0n))v[0]=1n;D.push(v)}
 let U=range(n).map(()=>BigInt(2+rand(3))),p=null;
 for(let tries=0;tries<30;tries++){let v=U.map(u=>F(BigInt(1+rand(Number(2n*u-1n))),2n));if(dotRat(D,v).every(isInt)){p=v;break}}
 if(!p)p=U.map(()=>F(1n));
 run(D,U,p,r);
}
// Explicit diagonal residue quotients with independent subgroup factors and varied slack.
for(let d1=2;d1<=4;d1++)for(let d2=2;d2<=4;d2++){
 let D=[[BigInt(d1),0n],[0n,BigInt(d2)],[1n,0n],[0n,1n]],U=[2n,3n,2n,2n],p=[F(1n),F(1n),F(1n),F(1n)];run(D,U,p,2)
}
// Literal connected cactus lower witness: rank r, max determinant W, hard block W-1,W plus units.
for(let r=2;r<=4;r++)for(let W=3;W<=12;W++){
 let D=[[BigInt(W-1),...range(r-1).map(()=>0n)],[BigInt(W),...range(r-1).map(()=>0n)],...range(r-1).map(j=>range(r).map(i=>i===j+1?1n:0n))];
 let [_,delta]=basis(D,r);assert(delta===BigInt(W),"lower max det");
 let E=[],dims=[W-1,W,...range(r-1).map(()=>2)];
 for(let j=0;j<dims.length;j++){let d=dims[j];for(let k=0;k<d;k++){E.push([j+":"+k,j+":"+k,j<2?0:k===0?j-1:-1,j,1]);E.push([j+":"+k,j+":"+((k+1)%d),-1,j,0]);}}
 for(let j=0;j<dims.length-1;j++)E.push([j+":0",(j+1)+":0",-1,-1,0]);
 let refs=E.map(e=>{let j=e[3],s=e[4];if(j<0)return F(1n);if(j>=2)return F(1n);let p=F(1n,BigInt(2*W-1));return s?p:sub(F(1n),p)}),
 signed=E.map(e=>{let j=e[3],s=e[4];if(j<0||j>=2)return F(1n);let p=F(j===0?-1n:1n);return s?p:sub(F(1n),p)});
 function marg(w){let M=new Map();E.forEach((e,j)=>{for(let h=0;h<3;h++){let k=h+":"+e[h];M.set(k,add(M.get(k)||zero(),w[j]))}});return M}
 let Mp=marg(refs),Mz=marg(signed);
 assert(refs.every(z=>cmp(z,zero())>0)&&[...Mp.values()].every(z=>isInt(z)&&cmp(z,zero())>0),"positive actual margins");
 assert([...Mp].every(([k,v])=>eq(v,Mz.get(k))),"signed actual witness");
 let m=(W-1)*(W-2)-1;
 assert(!range(m+1).some(x=>range(m+1).some(y=>(W-1)*x+W*y===m)),"sharp actual lower");
 counters.connectedSharp++;
}
console.log(JSON.stringify({status:"PASS",...counters}));
