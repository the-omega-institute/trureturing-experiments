const assert=(x,m)=>{if(!x)throw Error(m)};
function vals(r,a,b,o,c,d,S){const D1=S*(r*r+a*a+d*d-S*S)+2n*r*a*d,D2=S*(r*r+b*b+c*c-S*S)+2n*r*b*c,N=S*(a*b+c*d)+r*(a*c+b*d)-(r*r-S*S)*o;return {D1,D2,N,Q:D1*D2-N*N}}
let controls=0;
for(let S of [1000n,10000n,100000n,1000000n])for(let code=0;code<243;code++){let z=code,p=[];for(let i=0;i<5;i++){p.push(BigInt(z%3-1));z=Math.floor(z/3)}
 for(let side of [0,1]){const base=side===0?[2n,5n,2n,5n,2n]:[50n,5n,2n,5n,2n],v=base.map((x,i)=>x*S+p[i]),o=2n*S+(side===0?-100n:100n);let [r,a,b,c,d]=v,q=vals(r,a,b,o,c,d,S);assert(q.D1>0n&&q.D2>0n&&q.Q<0n&&(side===0?q.N>0n:q.N<0n),'strict jointly varying squeeze');controls++}
}
// Exact original 18-cell singleton boundary rows: both actual endpoint types agree at target2.
for(const [r,a,b,o,c,d,sgn] of [[2n,5n,2n,2n,5n,2n,1],[50n,5n,2n,2n,5n,2n,-1]]){let q=vals(r,a,b,o,c,d,1n);assert(q.Q===0n&&(sgn>0?q.N>0n:q.N<0n),'root');}
// Literal general closure, using selected-slot occurrence bits, actual octagon layer ledger generated from valid moves.
const n=8,P=e=>[Math.floor(e/n),e%n],K=(a,b)=>Math.min(a,b)*n+Math.max(a,b),init=[15,23,31,38,39],path=[[15,2],[23,3],[39,30],[31,6],[38,29],[30,5],[3,21],[2,13],[5,14],[6,15],[29,20],[21,12],[13,38],[14,39],[12,23],[20,31]];
let edges=Array.from({length:8},(_,i)=>K(i,(i+1)%8)).concat(init),now=new Map(edges.map((e,i)=>[e,i])),rows=[],temp=13,final=24;
for(let [old,nw] of path){let [a,b]=P(old),[c,d]=P(nw),oldid=now.get(old);now.delete(old);let id=init.includes(nw)?final++:temp++;edges[id]=nw;now.set(nw,id);rows.push({owner:[oldid,now.get(K(a,c)),now.get(K(a,d)),id,now.get(K(b,d)),now.get(K(b,c))],mark:[1,0,0,1,0,0]})}
function peel(rows,initial,pick){let known=new Set(initial),done=new Set(),hist=[];
for(;;){
 rows.forEach((r,t)=>{if(r.owner.every(e=>known.has(e)))done.add(t)});
 let eligible=new Map(),singletons=[];
 for(let t=0;t<rows.length;t++)if(!done.has(t)){
 let r=rows[t],u=r.owner.map((e,j)=>known.has(e)?-1:j).filter(j=>j!==-1);if(u.length!==1)continue;
 let j=u[0],e=r.owner[j],o=r.owner[(j+3)%6];singletons.push({t,j,e});
 let ms=[];rows.forEach((z,s)=>{if(!done.has(s))z.owner.forEach((f,k)=>{if(f===o)ms.push(z.mark[k])})});
 if(ms.length&&ms.every(x=>x===ms[0]))eligible.set(e,'B');
 let all=[];rows.forEach(z=>z.owner.forEach((f,k)=>{if(f===e)all.push(z.mark[k])}));
 if(r.mark[j]===1&&all.every(x=>x===1))eligible.set(e,'C');
 }
 for(let {t,j,e} of singletons){if(singletons.some(q=>q.e===e&&rows[q.t].mark[q.j]!==rows[t].mark[j]))eligible.set(e,'A')}
 if(!eligible.size)break;let [e,rule]=pick([...eligible]);assert(!known.has(e),'fresh');known.add(e);hist.push([e,rule]);
}
return {known:[...known].sort((a,b)=>a-b),history:hist}}
let initial=[...Array(13).keys(),24,25,26,27,28],first=peel(rows,initial,a=>a[0]),last=peel(rows,initial,a=>a.at(-1));assert(first.known.length===29&&last.known.length===29,'octagon closure');

let seed=97143,rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n), comparable=0,added=0;
for(let trial=0;trial<3000;trial++){
 let L=2+rand(23),T=1+rand(20),r=Array.from({length:T},()=>{let j=rand(3);return {owner:Array.from({length:6},()=>rand(L)),mark:Array.from({length:6},(_,k)=>+(k%3===j))}});
 let start=Array.from({length:L},(_,i)=>i).filter(()=>rand(3)!==0);
 let a=peel(r,start,x=>x[0]),b=peel(r,start,x=>x.at(-1)),c=peel(r,start,x=>x[rand(x.length)]);
 assert(JSON.stringify(a.known)===JSON.stringify(b.known)&&JSON.stringify(a.known)===JSON.stringify(c.known),'closure order independence');
 comparable++;added+=a.history.length;
}
console.log(JSON.stringify({status:'PASS',controls,octagon:[first.history,last.history],comparable,added}));
