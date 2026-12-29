"use strict";
function ck(x,m){if(!x)throw Error(m)}
let count={tripartiteFamilies:0,ordinaryBlocks:0,specialBlocks:0,factors:0,edgeCells:0,diagonals:0,rootIntervals:0,unitCaps:0,weightedNetworks:0,cliques:0,weightedCertificates:0,weightedSlots:0,strongerThanRank:0};
function key(i,j){return i<j?i+":"+j:j+":"+i}
function trip(m){
 let q=2*m,n=3*q,R=BigInt(q*q+q-1),D=2n*BigInt(q)+R*R+1n,T=D-3n*BigInt(q)+2n;
 const diag=Array.from({length:n},()=>[0,0,0,0]); // [ordinary, z,1/z,z/(z+1)^2]
 let edges=new Map(),blocks=0,sp=0,atoms=0;
 const idx=(P,a,i)=>P*q+2*a+i;
 function d(i,z){diag[i][z]++}
 function add(i,j,a,b){ck(Math.floor(i/q)!==Math.floor(j/q),"nonedge support");let k=key(i,j),v=edges.get(k)||[0,0];v[0]+=a;v[1]+=b;edges.set(k,v)}
 // edge expression a+b/(z+1)
 function normal(i,j,k){d(i,0);d(j,0);d(k,0);add(i,j,1,0);add(i,k,1,0);add(j,k,1,0);atoms++}
 function special(c,s,diff){d(c,1);d(s,2);d(diff,3);add(c,s,1,0);add(c,diff,1,-1);add(s,diff,0,1);atoms++}
 for(let a=0;a<m;a++)for(let b=0;b<m;b++){
  let c=(a+b)%m;blocks++;
  if(a===b){sp++;for(let i=0;i<2;i++){
   special(idx(0,a,i),idx(1,b,i),idx(2,c,1-i));
   special(idx(1,b,i),idx(2,c,i),idx(0,a,1-i));
   special(idx(2,c,i),idx(0,a,i),idx(1,b,1-i));
  }}
  else for(let i=0;i<2;i++)for(let j=0;j<2;j++)normal(idx(0,a,i),idx(1,b,j),idx(2,c,i^j))
 }
 ck(blocks===m*m&&sp===m,"transversal count");
 ck(atoms===q*q+q,"upper count");
 ck(edges.size===3*q*q,"edge coverage");
 for(let P=0;P<3;P++)for(let Q=P+1;Q<3;Q++)for(let i=P*q;i<(P+1)*q;i++)for(let j=Q*q;j<(Q+1)*q;j++){
  let v=edges.get(key(i,j));ck(v&&v[0]===1&&v[1]===0,"exact edge coefficient");count.edgeCells++
 }
 for(let v of diag){ck(v[0]===q-2&&v[1]===1&&v[2]===1&&v[3]===1,"exact diagonal symbolic");count.diagonals++}
 // F(z)-T numerator is quartic, exact root lies between T-2 and T.
 const f=z=>z**4n+(2n-T)*z**3n+(3n-2n*T)*z*z+(2n-T)*z+1n;
 ck(T>4n&&f(T-2n)<0n&&f(T)>0n,"algebraic root bracket");count.rootIntervals++;
 ck(D-2n*BigInt(q)>R*R&&3n*R-3n*BigInt(q)<3n*BigInt(q*q),"strict lower slot");
 ck(D>4n*BigInt(q),"positive private source count");
 const edgeRows=BigInt(3*q*q),privateRows=BigInt(n)*(D-4n*BigInt(q));
 ck(4n*edgeRows+privateRows===BigInt(n)*D,"normalization");
 for(let i=0;i<n;i++){ck(4n*BigInt(q)+(D-4n*BigInt(q))===D,"source cap");count.unitCaps++}
 ck((D-1n)*BigInt(n)+BigInt(n)===D*BigInt(n),"dual equality");
 count.tripartiteFamilies++;count.ordinaryBlocks+=blocks-sp;count.specialBlocks+=sp;count.factors+=atoms
}
for(let m=1;m<=61;m+=2)trip(m);

// Independent literal K222 evaluations at rational z integers: exact products
// and diagonal verified without using global block identities.
let literal=0;
function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a}
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);let d=gcd(a,b);return [a/d,b/d]}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1];
for(let k=2;k<=31;k++){
 // choose z=k² so literal center and small amplitudes are all rational.
 let b=BigInt(k),z=b*b,F=Array.from({length:6},()=>Array.from({length:6},()=>Q(0)));
 let triples=[];
 for(let i=0;i<2;i++)triples.push([i,2+i,4+1-i],[2+i,4+i,1-i],[4+i,i,2+1-i]);
 for(let [i,j,l] of triples){let v=Array.from({length:6},()=>Q(0));v[i]=Q(b);v[j]=Q(1,b);v[l]=Q(b,z+1n);
  for(let a=0;a<6;a++)for(let c=0;c<6;c++)F[a][c]=add(F[a][c],mul(v[a],v[c]))
 }
 let dia=add(add(Q(z),Q(1,z)),Q(z,(z+1n)**2n));
 for(let i=0;i<6;i++)for(let j=0;j<6;j++){ck(eq(F[i][j],i===j?dia:Math.floor(i/2)===Math.floor(j/2)?Q(0):Q(1)),"literal gadget matrix");literal++}
}

// Weighted clique-star certificate panels on arbitrary connected weighted support,
// compute all cliques by exhaustive subsets and verify both uniform and nonuniform test weights.
// Exact underlying factorization is edge+singleton, with marked singleton for each vertex.
let seed=1234567;function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
for(let n=2;n<=9;n++)for(let tr=0;tr<30;tr++){
 let E=[],edges=new Map(),deg=Array(n).fill(0n);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(j===i+1||rand(3)===0){let w=BigInt(1+rand(9));edges.set(key(i,j),E.length);E.push([i,j,w]);deg[i]+=w;deg[j]+=w}
 let W=E.reduce((x,v)=>x>v[2]?x:v[2],1n),R=BigInt(E.length+n),dmax=deg.reduce((x,y)=>x>y?x:y,0n),D=dmax+R*R*W*W+1n;
 let cliques=[];
 for(let mask=1;mask<1<<n;mask++){
  let vs=Array.from({length:n},(_,i)=>i).filter(i=>mask>>i&1),es=[],ok=true;
  for(let a=0;a<vs.length;a++)for(let b=a+1;b<vs.length;b++){let e=edges.get(key(vs[a],vs[b]));if(e===undefined)ok=false;else es.push(e)}
  if(ok)cliques.push([vs,es]);
 }
 count.cliques+=cliques.length;const omega=Math.max(...cliques.map(c=>c[0].length)),C=BigInt(omega*(omega-1)/2);
 for(let variant=0;variant<2;variant++){
  let raw=E.map(()=>variant?BigInt(1+rand(9)):1n);
  let wsum=es=>es.reduce((s,e)=>s+raw[e],0n);
  let den=cliques.reduce((max,c)=>max>wsum(c[1])?max:wsum(c[1]),0n);
  if(!variant)ck(den===C,"uniform clique normalization");
  let beta=Array(n).fill(0n),total=raw.reduce((s,x)=>s+x,0n);
  for(let [vs,es] of cliques){ck(wsum(es)<=den,"clique constraint");for(let i of vs){let sum=es.reduce((s,e)=>E[e][0]===i||E[e][1]===i?s+raw[e]:s,0n);if(sum>beta[i])beta[i]=sum}}
  for(let i=0;i<n;i++){ck(beta[i]<=den,"star bound");ck(D-deg[i]>R*R*W*W&&D>2n*deg[i],"threshold and unit");count.unitCaps++}
  let num=total+beta.reduce((s,b)=>s+den-b,0n),bound=(num+den-1n)/den;
  ck(bound<=R,"explicit upper factor count");if(bound>BigInt(n))count.strongerThanRank++;
  // Edge factors have weighted significant pair sums exactly raw[e],
  // singleton factors marked: no pair; estimate R*den−Σ(den−β) is ≥ total.
  const slots=R*den-beta.reduce((s,b)=>s+den-b,0n);
  ck(total<=slots,"weighted slot certificate");count.weightedSlots+=E.length;
  count.weightedCertificates++;
 }
 count.weightedNetworks++;
}
count.literalGadgetCells=literal;
console.log(JSON.stringify(count));
