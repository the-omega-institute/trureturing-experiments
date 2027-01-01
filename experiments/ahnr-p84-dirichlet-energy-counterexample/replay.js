let cases=0,contracts=0,degreeChecks=0,linkChecks=0;
const qlist=[8,10,12,14,20,32];
for(let q of qlist)for(let L of [...Array.from({length:100},(_,i)=>i+1),512,1024]){
 let G=new Map(),faces=[];
 let V=i=>`v${i}`,F=(i,s)=>`f${i}:${s}`,P=(i,s,j)=>`p${i}:${s}:${j}`;
 function add(a,b){if(a===b)throw Error("loop");if(!G.has(a))G.set(a,new Set());if(!G.has(b))G.set(b,new Set());G.get(a).add(b);G.get(b).add(a)}
 function face(a,b,c){add(a,b);add(a,c);add(b,c);faces.push([a,b,c])}
 for(let i=0;i<=L;i++)for(let s of [0,1])face(V(i),V(i+1),F(i,s));
 for(let i=1;i<=L;i++)for(let s of [0,1]){
  let fan=[F(i-1,s),...Array.from({length:q/2-3},(_,j)=>P(i,s,j)),F(i,s)];
  for(let j=0;j+1<fan.length;j++)face(V(i),fan[j],fan[j+1])
 }
 let degrees=new Map([...G].map(([k,v])=>[k,v.size]));
 for(let i=1;i<=L;i++)if(degrees.get(V(i))!==q)throw Error("initial degree");
 for(let i=2;i<=L;i++){
  let a=V(1),b=V(i),common=[...G.get(a)].filter(v=>G.get(b).has(v));
  if(common.length!==2||!common.includes(F(i-1,0))||!common.includes(F(i-1,1)))throw Error("common");
  for(let v of [...G.get(b)]){G.get(v).delete(b);if(v!==a)add(a,v)}
  G.get(a).delete(b);G.delete(b);
  faces=faces.map(f=>f.map(v=>v===b?a:v)).filter(f=>new Set(f).size===3);contracts++
 }
 let hub=V(1),expected=(q-4)*L+4;
 if(G.get(hub).size!==expected)throw Error("hub degree");
 for(let [v,d]of degrees)if(!/^v[1-9]/.test(v)||!Number.isInteger(+v.slice(1))||+v.slice(1)>L){
  if(!G.has(v)||d-G.get(v).size>1)throw Error("loss");degreeChecks++
 }
 let link=new Map();
 for(let f of faces)if(f.includes(hub)){
  let [a,b]=f.filter(v=>v!==hub);
  if(!link.has(a))link.set(a,new Set());if(!link.has(b))link.set(b,new Set());
  link.get(a).add(b);link.get(b).add(a)
 }
 if(link.size!==expected||[...link].some(([v,N])=>N.size!==2))throw Error("link degree");
 let seen=new Set(),todo=[link.keys().next().value];
 while(todo.length){let v=todo.pop();if(seen.has(v))continue;seen.add(v);todo.push(...link.get(v))}
 if(seen.size!==expected)throw Error("link connectivity");
 linkChecks++;cases++
}
let radiusMargin=86751n*49n-190000n*22n;
if(radiusMargin<=0n)throw Error("radius");
console.log({cases,contracts,degreeChecks,linkChecks,radiusMargin:String(radiusMargin)});
