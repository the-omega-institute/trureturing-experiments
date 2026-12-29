const assert=(b,m)=>{if(!b)throw Error(m)};
const plus=(a,b)=>a.map((x,i)=>x+b[i]); const key=a=>a.join(',');
function* comps(n,d,p=[]){if(n===0){if(d===0)yield p;return} if(n===1){yield [...p,d];return}for(let j=0;j<=d;j++)yield* comps(n-1,d-j,[...p,j])}
function cycles(E,L,R){
 const adj=Array.from({length:L+R},()=>[]); E.forEach(([u,v],i)=>{adj[u].push([L+v,i]);adj[L+v].push([u,i])});
 const out=new Map;
 for(let s=0;s<L+R;s++){
  function dfs(v,vs,es){for(const [w,e] of adj[v]){
    if(w===s && vs.length>=4){
      const path=[...es,e],id=path.slice().sort((a,b)=>a-b).join(',');
      const set=new Set(vs); if(E.filter(([u,v])=>set.has(u)&&set.has(L+v)).length!==path.length)continue;
      if(!out.has(id)){const mv=Array(E.length).fill(0); path.forEach((a,i)=>mv[a]=i%2===0?1:-1);out.set(id,mv)}
    }else if(w>s&&!vs.includes(w))dfs(w,[...vs,w],[...es,e])
  }}dfs(s,[s],[])
 }return [...out.values()]
}
const margin=(E,L,R,x)=>{const a=Array(L+R).fill(0);E.forEach(([u,v],i)=>{a[u]+=x[i];a[L+v]+=x[i]});return a};
let graphs=0, fibers=0, tables=0, cyclesChecked=0, embedding=0, binaryPanels=0,binaryTables=0;
for(let l=0;l<=3;l++)for(let r=0;r<=3;r++)for(let mask=0;mask<2**(l*r);mask++){
 const old=[];for(let u=0;u<l;u++)for(let v=0;v<r;v++)if(mask & (1<<(u*r+v)))old.push([u,v]);
 const E=[...old,...Array.from({length:l},(_,u)=>[u,r]),...Array.from({length:r},(_,v)=>[l,v]),[l,r]];
 const C=cycles(E,l+1,r+1),CO=cycles(old,l,r),degree=c=>c.filter(v=>v===1).length;
 assert(Math.max(0,...C.map(degree))===(old.length?Math.max(2,...CO.map(degree)):0),'degree');
 graphs++;
 for(const c of C){const p=c.map(x=>Math.max(x,0)),n=c.map(x=>Math.max(-x,0)), b=margin(E,l+1,r+1,p);assert(key(b)===key(margin(E,l+1,r+1,n)),'cycle degree');
  const support=E.map(([u,v],i)=>[b[u]>0&&b[l+1+v]>0,i]).filter(([b])=>b).map(([,i])=>i);
  let got=[];for(const t of comps(support.length,degree(c))){const x=Array(E.length).fill(0);support.forEach((id,i)=>x[id]=t[i]);if(key(margin(E,l+1,r+1,x))===key(b))got.push(key(x))}
  assert(got.length===2 && got.includes(key(p))&&got.includes(key(n)),'indispensability');cyclesChecked++;
 }
 for(let d=0;d<=3;d++){
  const f=new Map;
  for(const x of comps(E.length,d)){const b=margin(E,l+1,r+1,x),k=key(b);if(!f.has(k))f.set(k,new Map);f.get(k).set(key(x),x);tables++;
   if(b[l]===0&&b[l+1+r]===0){assert(x.slice(old.length).every(z=>z===0),'bottom');embedding++}
  }
  for(const group of f.values()){fibers++;const start=group.values().next().value, seen=new Set([key(start)]),queue=[start];for(let q=0;q<queue.length;q++)for(const c of C)for(const sign of [1,-1]){const y=plus(queue[q],c.map(z=>z*sign)),k=key(y);if(y.some(z=>z<0)||seen.has(k))continue;assert(group.has(k),'margin');seen.add(k);queue.push(y)}
   assert(seen.size===group.size,'connectivity');
  }
 }
}
for(let r=1;r<=3;r++)for(let masks=1;masks<2**(2**r);masks++){
 const top=[];for(let col=0;col<2**r;col++)if(masks & (1<<col)){let s=0;for(let i=0;i<r;i++)s|=1<<(2*i+((col>>i)&1));top.push(s)}
 const S=[];for(let s=0;s<2**(2*r);s++)if(top.some(t=>(s&t)===s))S.push(s);
 const m=x=>{const b=Array(2*r).fill(0);S.forEach((s,j)=>{for(let i=0;i<2*r;i++)if((s>>i)&1)b[i]+=x[j]});return b};
 for(let d=0;d<=2;d++){const orig=new Set;for(const z of comps(top.length,d)){const x=S.map(s=>top.includes(s)?z[top.indexOf(s)]:0);orig.add(key(m(x)))}
 for(const x of comps(S.length,d)){const b=m(x);if(orig.has(key(b))){assert(x.every((v,j)=>v===0||top.includes(S[j])),'binary exposed face');binaryTables++}}}
 binaryPanels++;
}
console.log(JSON.stringify({graphs,fibers,tables,cyclesChecked,embedding,binaryPanels,binaryTables,status:'PASS'}));
