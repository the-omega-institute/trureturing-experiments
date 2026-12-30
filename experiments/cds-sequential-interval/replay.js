// Exact complete small-fibre replay for the recursive leaf-clique pure-lex theorem.
const check=(b,m)=>{if(!b)throw Error(m)};
const cases=[
{dims:[2,3],cliques:[[0],[1]],max:5},
{dims:[2,2,3],cliques:[[0,1],[1,2]],max:5},
{dims:[2,2,2,2],cliques:[[0,1],[1,2],[2,3]],max:5},
{dims:[2,2,2,3],cliques:[[0,1],[0,2],[0,3]],max:4},
{dims:[2,2,2,2,2],cliques:[[0,1,2],[1,2,3],[2,3,4]],max:4},
{dims:[2,2,2,2,2,2],cliques:[[0,1],[1,2],[1,3],[3,4],[3,5]],max:3},
{dims:[2,2,2,2,2],cliques:[[0,1],[2,3],[3,4]],max:4}
];
let totals={tables:0,fibres:0,prefixes:0,moves:0,nonminimal:0};
for(const {dims,cliques,max} of cases){
 let A=[];function states(a){if(a.length===dims.length){A.push(a);return}for(let j=0;j<dims[a.length];j++)states([...a,j])}states([]);
 // Listed clique order is a running-intersection construction and new vars occur as suffix blocks.
 let used=new Set;
 for(const C of cliques){let S=C.filter(v=>used.has(v));check(!S.length||cliques.slice(0,cliques.indexOf(C)).some(K=>S.every(v=>K.includes(v))),"running intersection");for(let v of C)used.add(v)}
 const n=A.length, tags=A.map(a=>cliques.map(C=>C.map(i=>a[i]).join(",")));
 let pairKey=(i,j)=>tags[i].map((t,k)=>[t,tags[j][k]].sort().join("|")).join(";");
 let P=new Map, desc=Array.from({length:n},()=>Array.from({length:n},()=>[]));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let q=pairKey(i,j);if(!P.has(q))P.set(q,[]);P.get(q).push([i,j])}
 for(let pairs of P.values())for(let [i,j] of pairs)for(let [a,b] of pairs){if(i<a&&i!==b&&j!==a&&j!==b){desc[i][j].push([a,b]);totals.moves++}}
 let cells=cliques.map(C=>[...new Set(A.map(a=>C.map(i=>a[i]).join(",")))]),idx=tags.map(t=>t.map((v,k)=>cells[k].indexOf(v)));
 function key(w){let y=cells.map(C=>Array(C.length).fill(0));for(let j=0;j<n;j++)if(w[j])for(let k=0;k<cells.length;k++)y[k][idx[j][k]]+=w[j];return JSON.stringify(y)}
 const lex=(u,v)=>{for(let i=0;i<n;i++)if(u[i]!==v[i])return u[i]-v[i];return 0};
 for(let total=0;total<=max;total++){
 let F=new Map,w=Array(n).fill(0);
 function multi(left,lo){if(left===0){let k=key(w);if(!F.has(k))F.set(k,[]);F.get(k).push(w.slice());totals.tables++;return}for(let j=lo;j<n;j++){w[j]++;multi(left-1,j);w[j]--}}
 multi(total,0);
 for(let fibre of F.values()){
 totals.fibres++;fibre.sort(lex);
 let pref=Array.from({length:n},()=>new Map);
 for(let a of fibre){
  let possible=false;for(let i=0;i<n&&!possible;i++)if(a[i])for(let j=i+1;j<n;j++)if(a[j]&&desc[i][j].length){let [u,v]=desc[i][j][0],b=a.slice();b[i]--;b[j]--;b[u]++;b[v]++;check(key(b)===key(a)&&lex(b,a)<0,"move");possible=true;break}
  check(possible===(lex(a,fibre[0])!==0),"lex local normal");
  if(possible)totals.nonminimal++;
  let k="";for(let i=0;i<n;i++){let M=pref[i];if(!M.has(k))M.set(k,new Set);M.get(k).add(a[i]);k+=a[i]+","}
 }
 for(let M of pref)for(let S of M.values()){let ar=[...S];check(S.size===Math.max(...ar)-Math.min(...ar)+1,"prefix gap");totals.prefixes++}
 }
 }
}
console.log("PASS exact complete fibres",totals);
