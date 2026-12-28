// Independent finite rational controls for tied-gauge grouping and derivative identities.
// These synthetic algebra panels are not sampled feasible global optima.
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b),q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);return [a/g,b/g]},add=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>q(x[0]*y[0],x[1]*y[1]),le=(x,y)=>x[0]*y[1]<=y[0]*x[1],eq=(x,y)=>le(x,y)&&le(y,x),sum=a=>a.reduce(add,q(0)),ck=x=>{if(!x)throw Error('failure')};
let seed=9231,rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n},C={panels:0,groupPairs:0,derivative:0,jensen:0,diagStrict:0};
for(let test=0;test<500;test++){
 let N=3+rand(12),h=[1],P=[20],w=Array.from({length:N},()=>q(1+rand(6)));
 for(let i=1;i<N;i++){h.push(h[i-1]+rand(3));P.push(P[i-1]-rand(2));}
 let left=new Set(Array.from({length:N},(_,i)=>i)),G=[];
 function link(i,j){return P[i]===P[j]&&(h[i]!==h[j]||((i+j)%3===0));}
 while(left.size){let g=[left.values().next().value];left.delete(g[0]);for(let i=0;i<g.length;i++)for(let j of [...left])if(link(g[i],j)){g.push(j);left.delete(j)}G.push(g)}
 G.sort((a,b)=>Math.min(...a.map(i=>h[i]))-Math.min(...b.map(i=>h[i]))||Math.max(...a.map(i=>h[i]))-Math.max(...b.map(i=>h[i])));
 let at=Array(N);G.forEach((g,j)=>g.forEach(i=>at[i]=j));
 for(let g=0;g<G.length;g++)for(let j=g+1;j<G.length;j++){ck(Math.max(...G[g].map(i=>h[i]))<=Math.min(...G[j].map(i=>h[i])));C.groupPairs++;}
 let t=q(4,5),one=q(1),u=G.map(()=>q(rand(6))),floor=(a,b)=>mul(t,q(Math.max(a,b),Math.min(a,b)));
 let S=h.map((a,i)=>h.map((b,j)=>add(floor(a,b),at[i]===at[j]?q(i===j?1:((i+j)%3),5):q(0))));
 let delta=G.map(g=>sum(g.flatMap(i=>g.map(j=>mul(mul(w[i],w[j]),sub(S[i][j],floor(h[i],h[j])))))));
 let ff=s=>sum(h.map((x,j)=>mul(mul(u[at[j]],w[j]),sub(floor(s,x),one))));
 for(let g=0;g<G.length;g++){
  ck(delta[g][0]>0n);C.diagStrict++;
  let direct=sum(G[g].flatMap(i=>h.map((x,j)=>mul(mul(mul(w[i],w[j]),u[at[j]]),sub(S[i][j],one)))));
  let via=add(sum(G[g].map(i=>mul(w[i],ff(h[i])))),mul(delta[g],u[g]));
  ck(eq(direct,via));C.derivative++;
 }
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=j+1;k<N;k++){
  if(h[i]===h[k])ck(eq(ff(h[j]),ff(h[i])));
  else ck(le(ff(h[j]),add(mul(q(h[k]-h[j],h[k]-h[i]),ff(h[i])),mul(q(h[j]-h[i],h[k]-h[i]),ff(h[k])))));
  C.jensen++;
 }
 C.panels++;
}
console.log(C);
