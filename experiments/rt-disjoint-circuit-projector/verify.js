"use strict";
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a}
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(b===0n)throw Error("zero");let g=gcd(a,b);return [a/g,b/g]}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),neg=x=>Q(-x[0],x[1]),sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),div=(x,y)=>Q(x[0]*y[1],x[1]*y[0]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1], le=(x,y)=>x[0]*y[1]<=y[0]*x[1], sum=xs=>xs.reduce(add,Q(0)),sq=x=>mul(x,x);
function ck(x,m){if(!x)throw Error(m)}
function sqrtFloor(n){if(n<=1n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let b=(a+n/a)>>1n;if(b>=a)return a;a=b}}
let count={families:0,geom:0,factors:0,tightRouteIdentities:0,routeBounds:0,fillers:0,singletons:0,unitCaps:0,semiseparablePivots:0,asymSimplex:0};
function consume(J,k){ck(J>=0n,"negative integer gap");let start=J,paid=0n;if(J>=k*k){let n=J/k;paid+=n*k;J-=n*k;count.singletons++}while(J){let n=sqrtFloor(J);ck(n<k,"small root");J-=n*n;paid+=n*n;count.singletons++}ck(paid===start,"integer gap exactly");return paid}
function panel(ss){
 const P=ss.map((s,a)=>ss.slice(0,a).reduce((q,x)=>q+BigInt(x),0n)),N=ss.reduce((q,x)=>q+BigInt(x),0n),H=2n*N+4n,k=P.slice(1).reduce((q,p)=>q*(2n*H-p),1n),D=k*k*H+1n,d=Q(1,D),t=sub(Q(1),d);
 const m=ss.length,idx=ss.flatMap((s,a)=>Array(s).fill(a)),pi=ss.map((s,a)=>Q(1,10n**BigInt(2*a))),amp=ss.map((s,a)=>Q(k,10n**BigInt(a)));
 const C=idx.map((a,i)=>idx.map((b,j)=>a!==b?Q(1):i===j?add(Q(1),mul(d,Q(ss[a]-1))):t));
 const M=idx.map((a,i)=>idx.map((b,j)=>a===b?C[i][j]:a<b?div(Q(1),t):t));
 for(let i=0;i<idx.length;i++){ck(eq(sum(idx.map((a,j)=>a===idx[i]?sub(C[i][j],Q(1)):Q(0))),Q(0)),"zero balance");for(let j=0;j<idx.length;j++){ck(eq(mul(M[i][j],M[j][i]),sq(C[i][j])),"geomean");count.geom++}}
 const h=ss.map((s,a)=>ss.map((_,b)=>a===b?Q(1):div(Q(1,10n**BigInt(Math.abs(a-b))),t)));
 let L=idx.map(()=>idx.map(()=>Q(0))),Nmat=idx.map(()=>idx.map(()=>Q(0)));
 for(let a=0;a<m;a++)for(let b=a;b<m;b++){
  let coefficient=a===b?sub(Q(1),sum(h[a].filter((_,j)=>j!==a))):h[a][b];ck(le(Q(0),coefficient)&&coefficient[0]>0n,"positive residual");
  let ids=idx.map((v,i)=>v===a||v===b?i:-1).filter(i=>i>=0);count.factors++;
  for(let i of ids)for(let j of ids){let x=idx[i],y=idx[j],lij=mul(coefficient,mul(amp[x],amp[y])),nij=mul(lij,div(C[i][j],M[i][j]));
   L[i][j]=add(L[i][j],lij);Nmat[i][j]=add(Nmat[i][j],nij);
   let gain=x===y?Q(1):x<y?div(Q(1),t):t;ck(eq(gain,div(M[i][j],C[i][j])),"gauge mismatch");count.tightRouteIdentities++}
 }
 for(let i=0;i<idx.length;i++)for(let j=0;j<idx.length;j++){
 let a=idx[i],b=idx[j],cap=mul(Q(k*k),pi[b]);ck(le(Nmat[i][j],cap),"moment cap");if(!eq(M[i][j],t))ck(eq(Nmat[i][j],cap),"strict active cap");
 ck(eq(L[i][j],mul(mul(amp[a],amp[b]),h[a][b])),"lift Gram");count.routeBounds++}
 for(let j=0;j<idx.length;j++){
 let a=idx[j],S=sum(idx.map((_,i)=>div(mul(Q(k*k),sub(M[i][j],t)),d))),R=sub(Q(D),S);
 ck(eq(S,add(Q(k*k*(BigInt(ss[a])+2n*P[a])),Q(P[a],H))),"target spend");
 let total=S;if(a>0){let x=sub(Q(2),Q(P[a],H)),r=div(x,Q(k*k));ck(le(Q(1),x)&&le(x,Q(k)),"filler moment");let orig=add(Q(k*k),x),aux=add(Q(1),div(Q(1),r));
 ck(le(orig,R)&&le(aux,Q(D))&&aux[1]===1n,"binary filler budget");R=sub(R,orig);total=add(total,orig);
 ck(R[1]===1n,"filler integral original");ck(eq(add(aux,Q(consume(D-aux[0],k))),Q(D)),"aux unit cap");count.fillers++;count.unitCaps++}
 ck(R[1]===1n,"remaining integer");ck(eq(add(total,Q(consume(R[0],k))),Q(D)),"target unit cap");count.unitCaps++}
 let A=h.map(row=>row.slice());for(let a=0;a<m;a++){ck(A[a][a][0]>0n,"positive pivot");for(let i=a+1;i<m;i++)for(let j=a+1;j<m;j++)A[i][j]=sub(A[i][j],div(mul(A[i][a],A[a][j]),A[a][a]));for(let i=a+1;i<m;i++)for(let j=a+1;j<m;j++)ck(le(Q(0),A[i][j]),"nonnegative Schur");count.semiseparablePivots++}
 count.families++;
}
for(let a=2;a<=6;a++)for(let b=2;b<=6;b++)for(let c=0;c<4;c++){panel(c===0?[1,a,b]:c===1?[a,1,b]:c===2?[a,b,1,2]:[1,a,b,3,1])}
for(let n=2;n<=15;n++){
 const ss=[1,...Array.from({length:n},(_,i)=>2+i%3)];panel(ss)
}
for(let s=2;s<=14;s++)for(let a=1;a<=11;a++){
 const raw=Array.from({length:s},(_,i)=>BigInt(1+(i+a)%11)),den=raw.reduce((u,v)=>u+v,0n),v=raw.map(n=>Q(n,den)),d=Q(1,37);
 const G=v.map((w,i)=>v.map((_,j)=>i===j?sub(div(d,w),d):neg(d)));
 for(let i=0;i<s;i++){ck(eq(sum(G[i].map((g,j)=>mul(g,v[j]))),Q(0)),"weighted simplex balance");for(let j=0;j<s;j++)if(i!==j)ck(eq(G[i][j],neg(d)),"negative cross");count.asymSimplex++;}
}

// Intrinsic projector criterion: disjoint supports and actual signed counter-controls.
count.projectorPanels=0;count.negativeControls=0;
for(let n=2;n<=16;n++)for(let k=1;k<=n;k++){
 let groups=Array.from({length:n},(_,i)=>i%k),v=Array.from({length:n},(_,i)=>Q(1+(i*7+n)%13)),norm=Array.from({length:k},(_,j)=>sum(v.filter((_,i)=>groups[i]===j).map(sq)));
 let P=v.map((a,i)=>v.map((b,j)=>groups[i]===groups[j]?div(mul(a,b),norm[groups[i]]):Q(0)));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){ck(le(Q(0),P[i][j]),"entrywise positive projection");ck(eq(sum(P[i].map((p,l)=>mul(p,P[l][j]))),P[i][j]),"idempotent");}
 for(let i=0;i<n;i++)ck(eq(sum(P[i].map((p,j)=>mul(p,v[j]))),v[i]),"positive range vector");count.projectorPanels++;
}
for(let n=3;n<=15;n++)for(let c=1;c<=5;c++){
 let w=Array.from({length:n-1},(_,i)=>Q(c+i));w.push(neg(sum(w)));let denom=sum(w.map(sq));
 let P=w.map((a,i)=>w.map((b,j)=>sub(Q(i===j?1:0),div(mul(a,b),denom))));
 ck(P[0][1][0]<0n,"negative offdiagonal");
 for(let i=0;i<n;i++){ck(eq(sum(P[i]),Q(1)),"positive range vector");for(let j=0;j<n;j++)ck(eq(sum(P[i].map((p,l)=>mul(p,P[l][j]))),P[i][j]),"idempotent");}
 count.negativeControls++;
}

// No-zero physical rows, including two and many nonsingleton circuits.
count.noZeroFamilies=0;
for(let a=2;a<=7;a++)for(let b=2;b<=7;b++){panel([a,b]);panel([a,b,2]);count.noZeroFamilies+=2}
for(let m=3;m<=10;m++){panel(Array.from({length:m},(_,i)=>2+(i%3)));count.noZeroFamilies++}
// Exact gauge-level exclusion on rational positive ratios, no log evaluations.
count.gaugePanels=0;count.crossFlatPanels=0;count.multiGaugeCrossFlatPanels=0;
let gs=[Q(1,3),Q(1,2),Q(2,3),Q(1),Q(3,2),Q(2),Q(3)];
function subsets(k){let out=[];for(let mask=1;mask<(1<<gs.length);mask++){let a=gs.filter((_,i)=>mask>>i&1);if(a.length<=k)out.push(a)}return out}
function gain(x,y){return le(x,y)?div(y,x):div(x,y)}
function widths(a){return gain(a[0],a.at(-1))}
const sets=subsets(3);
for(let a of sets)for(let b of sets)for(let seed=0;seed<5;seed++){
 let wa=a.map((_,i)=>Q(1+(seed+3*i)%5)),wb=b.map((_,i)=>Q(1+(2*seed+i)%7));wa=wa.map(w=>div(w,sum(wa)));wb=wb.map(w=>div(w,sum(wb)));
 let fa=a.map(x=>sum(b.map((y,j)=>mul(wb[j],gain(x,y))))),fb=b.map(y=>sum(a.map((x,i)=>mul(wa[i],gain(x,y)))));count.gaugePanels++;
 if(!fa.every(x=>eq(x,fa[0]))||!fb.every(x=>eq(x,fa[0])))continue;
 count.crossFlatPanels++;ck(a.length<=2&&b.length<=2,"strict convex level count");
 if(a.length===1&&b.length===1)continue;
 count.multiGaugeCrossFlatPanels++;
 let R=fa[0];ck(!le(R,Q(1)),"strict t");
 // Minimal balanced internal split is only possible for widths strictly below 1/t.
 ck(!(le(widths(a),R)&&!eq(widths(a),R)&&le(widths(b),R)&&!eq(widths(b),R)),"no two levels under balanced widths");
}
console.log(JSON.stringify(count));
