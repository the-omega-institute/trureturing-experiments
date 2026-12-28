"use strict";
const range=n=>Array.from({length:n},(_,i)=>i);
function product(lists){let out=[[]];for(const xs of lists)out=out.flatMap(a=>xs.map(x=>[...a,x]));return out;}
function parts(n,k){let p=[];function rec(xs,m){if(xs.length===n){p.push(xs);return;}for(let a=0;a<=Math.min(m,k-1);a++)rec([...xs,a],Math.max(m,a+1));}rec([],0);return p;}
function allTables(dims,caps,Y){
 const pts=product(dims.map(range)), seen=new Set();
 for(const maps of product(dims.map((n,i)=>parts(n,caps[i])))){
  const keys=pts.map(pt=>pt.map((v,i)=>maps[i][v]).join(","));
  const cells=[...new Set(keys)], idx=keys.map(k=>cells.indexOf(k));
  for(const labels of product(cells.map(()=>range(Y))))seen.add(idx.map(j=>labels[j]).join(""));
 }
 return [...seen];
}
function diag(pts,dims,caps,Y,box,obs){
 const inBox=(p,i)=>box[i].includes(p);
 const index=new Map(pts.map((pt,j)=>[pt.join(","),j]));
 const ax=[];
 for(let i=0;i<dims.length;i++){
  const cs=product(dims.map((n,j)=>j===i?[0]:range(n)));
  const ctx=cs.filter(p=>p.some((v,j)=>j!==i&&!inBox(v,j)));
  function slice(v,contexts){return contexts.map(p=>{const q=[...p];q[i]=v;return obs[index.get(q.join(","))];}).join("");}
  const outs=range(dims[i]).filter(v=>!inBox(v,i)), fulls=new Set(outs.map(v=>slice(v,cs))), matched=new Set(outs.map(v=>slice(v,ctx)));
  const innerP=new Map(box[i].map(v=>[v,slice(v,ctx)]));
  let m=fulls.size,c=new Set([...innerP.values()].filter(p=>!matched.has(p))).size;
  if(m+c>caps[i])return null;
  ax.push({outs,innerP,m,c,match:v=>outs.filter(a=>slice(a,ctx)===innerP.get(v)),tight:m+c===caps[i]});
 }
 const holes=pts.filter(pt=>pt.every(inBox));
 return holes.map(x=>{
  const constraints=ax.flatMap((a,i)=>a.tight&&a.match(x[i]).length?[new Set(a.match(x[i]).map(v=>{let p=[...x];p[i]=v;return Number(obs[index.get(p.join(","))]);}))]:[]);
  if(!constraints.length)return range(Y).reduce((m,a)=>m|(1<<a),0);
  const intersection=[...constraints[0]].filter(v=>constraints.every(s=>s.has(v)));
  if(constraints.length>=2&&(intersection.length!==1||constraints.some(s=>s.size!==1)))throw Error("corner");
  return intersection.reduce((m,a)=>m|(1<<a),0);
 });
}
const factorial=n=>{let a=1;for(let j=2;j<=n;j++)a*=j;return a;};
function stirling(n,r){if(n===0)return r===0?1:0;if(r===0||r>n)return 0;return stirling(n-1,r-1)+r*stirling(n-1,r);}
function polyMul(a,b){const c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;}
function rankPoly(map){const sizes=[...new Set(map)].map(c=>map.filter(x=>x===c).length);
return sizes.reduce((a,n)=>polyMul(a,[0,...range(n).map(j=>stirling(n,j+1)*(j%2?-1:1)*factorial(j))]),[1]);}
let countChecks=0,partitionChecks=0,rankChecks=0;
let panels=0,boxes=0,obsCount=0,compatible=0,pointChecks=0,unique=0,ambiguous=0,whole=0,tablesCount=0;
for(const [dims,Y] of [[[],1],[[],2],[[1],2],[[1,2],2],[[1,1,2],2],[[2,2],1],[[2],2],[[3],3],[[2,2],2],[[3,2],2],[[3,2],3],[[3,3],2],[[4,2],2],[[2,2,2],2]]){
 const pts=product(dims.map(range));
 const B=product(dims.map(n=>range((1<<n)-1).map(k=>range(n).filter(a=>((k+1)>>a)&1))));
 for(const caps of product(dims.map(n=>range(n).map(j=>j+1)))){
  panels++;const tables=allTables(dims,caps,Y);tablesCount+=tables.length;
  for(const box of B){
   boxes++;const hs=pts.map((p,j)=>p.every((v,i)=>box[i].includes(v))?j:-1).filter(j=>j>=0);
   const os=range(pts.length).filter(j=>!hs.includes(j));
   const truth=new Map();
   for(const table of tables){
    const key=os.map(j=>table[j]).join("");
    if(!truth.has(key))truth.set(key,hs.map(()=>0));
    const row=truth.get(key);row.count=(row.count||0)+1;
    hs.forEach((j,i)=>truth.get(key)[i]|=1<<Number(table[j]));
   }
   for(const vals of product(os.map(()=>range(Y)))){
    const key=vals.join(""),want=truth.get(key);let obs=pts.map(()=>"?");os.forEach((j,i)=>obs[j]=String(vals[i]));
    const got=diag(pts,dims,caps,Y,box,obs);obsCount++;
    // Independent completion count: direct observed fibre constraint and descending partition inversion.
    const psets=product(dims.map((n,i)=>parts(n,caps[i]))).map(maps=>{
      const keys=pts.map(pt=>pt.map((v,i)=>maps[i][v]).join(","));
      return {maps,keys,c:new Set(keys).size,rank:maps.reduce((s,a)=>s+new Set(a).size,0)};
    }).sort((a,b)=>a.rank-b.rank);
    const leq=(P,Q)=>P.maps.every((a,i)=>a.every((v,j)=>a.every((u,k)=>u!==v||Q.maps[i][j]===Q.maps[i][k])));
    let total=0; const ranked=new Map(), weighted=new Map();
    for(let pi=0;pi<psets.length;pi++){
      const P=psets[pi], seen=new Map();let bad=false;
      for(const j of os){const k=P.keys[j];if(seen.has(k)&&seen.get(k)!==obs[j]){bad=true;break;}seen.set(k,obs[j]);}
      const f=bad?0:Y**(P.c-seen.size);
      const restrictOK=P.maps.every((map,i)=>map.every((v,a)=>map.every((w,b)=>{
        if(v!==w)return true;
        const aOut=!box[i].includes(a), bOut=!box[i].includes(b);
        return pts.filter(p=>p[i]===a).every(p=>{
          const q=[...p];q[i]=b;const j=pts.findIndex(x=>x.join(",")===p.join(",")), k=pts.findIndex(x=>x.join(",")===q.join(","));
          return !(aOut&&bOut||p.some((x,l)=>l!==i&&!box[l].includes(x)))||obs[j]===obs[k];
        });
      })));
      const free=P.maps.map((map,i)=>new Set(box[i].map(a=>map[a]).filter(c=>!map.some((v,a)=>v===c&&!box[i].includes(a)))).size).reduce((a,b)=>a*b,1);
      const f2=restrictOK?Y**free:0;
      if(f!==f2)throw Error("partition formula mismatch");
      partitionChecks++;
      let exact=f;
      for(let qi=0;qi<pi;qi++)if(leq(P,psets[qi]))exact-=psets[qi].exact;
      P.exact=exact;if(exact<0)throw Error("negative canonical count");total+=exact;
      const canonicalKey=P.maps.map(m=>new Set(m).size).join(",");
      ranked.set(canonicalKey,(ranked.get(canonicalKey)||0)+exact);
      const polys=P.maps.map(rankPoly);
      for(const degrees of product(polys.map((p,i)=>range(Math.min(p.length,caps[i]+1))))){
       const coefficient=degrees.reduce((v,r,i)=>v*polys[i][r],f);
       if(!coefficient)continue;if(!Number.isSafeInteger(coefficient))throw Error("unsafe rank coefficient");
       const key=degrees.join(",");weighted.set(key,(weighted.get(key)||0)+coefficient);
      }
    }
    for(const key of new Set([...ranked.keys(),...weighted.keys()])){
      if((ranked.get(key)||0)!==(weighted.get(key)||0))throw Error("rank polynomial");rankChecks++;
    }
    if(total!==(want?.count||0))throw Error("count "+JSON.stringify({dims,caps,Y,box,obs,total,w:want?.count||0}));
    countChecks++;
    if(Boolean(got)!==Boolean(want))throw Error("feasibility "+JSON.stringify({dims,caps,Y,box,obs,want,got}));
    if(want){
     compatible++;
     if(got.join(",")!==want.join(","))throw Error("point");
     if(got.every(m=>(m&(m-1))===0))whole++;
     for(const m of got){pointChecks++;if((m&(m-1))===0)unique++;else ambiguous++;}
    }
   }
  }
 }
}
console.log({panels,boxes,obsCount,compatible,pointChecks,unique,ambiguous,whole,tablesCount,countChecks,partitionChecks,rankChecks});
