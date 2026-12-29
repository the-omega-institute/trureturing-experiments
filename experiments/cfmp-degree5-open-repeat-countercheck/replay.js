const n=14,initial=[12,108,26,63,62,122,39,49,52,40,38],path=[[62,77],[63,47],[49,80],[108,78],[52,33],[38,81],[39,82],[80,123],[40,19],[26,5],[12,83],[33,17],[82,167],[81,125],[47,18],[19,4],[77,92],[78,97],[83,6],[5,62]];
const P=e=>[Math.floor(e/n),e%n],K=(a,b)=>Math.min(a,b)*n+Math.max(a,b),B=(a,b)=>Math.abs(a-b)===1||Math.abs(a-b)===n-1,assert=(b,m)=>{if(!b)throw Error(m)};
function cross(e,f){let [a,b]=P(e),[c,d]=P(f);return a<c&&c<b&&b<d||c<a&&a<d&&d<b}
let state=new Map(initial.map(e=>[e,{birth:0,sides:0}])),completed=[],rows=[];
for(let t=0;t<path.length;t++){
 const [old,ne]=path[t],edges=[...state.keys()];assert(edges.length===n-3&&!edges.some(e=>edges.some(f=>cross(e,f))),'triangulation');assert(state.has(old)&&!state.has(ne)&&cross(old,ne),'flip');
 const q=P(old).flatMap(a=>P(ne).map(b=>K(a,b)));assert(q.every(e=>state.has(e)||B(...P(e))),'four actual sides');
 const o=state.get(old);if(o.birth){assert(o.sides>=3,'completed temporary low degree');completed.push({edge:P(old),birth:o.birth,death:t+1,degree:o.sides+2})}
 state.delete(old);for(let e of q)if(state.has(e))state.get(e).sides++;
 state.set(ne,{birth:t+1,sides:0});rows.push([...state.keys()].sort((a,b)=>a-b));
}
assert(path[0][0]===path.at(-1)[1]&&initial.includes(path[0][0]),'removed original returned');
const final=[...state.keys()].sort((a,b)=>a-b);assert(final.join()!==initial.slice().sort((a,b)=>a-b).join(),'not a closed loop');
console.log(JSON.stringify({status:'PASS',n,initial:initial.map(P),final:final.map(P),completed,returned:P(path[0][0]),numFlips:path.length}));
