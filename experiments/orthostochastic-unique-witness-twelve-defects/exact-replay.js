// Exact replay for positive 4x4 naive orthostochastic unique-witness defect bound.
// Each independently executable enumerator is kept in a function.
const assert = require('node:assert/strict');
function replay0() {
const P=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
let M=[[[0,5]],[[1,4]],[[2,3]]].map(x=>x[0]);
let tri=[[0,1,3],[0,2,4],[1,2,5],[3,4,5]];
let constraint=Array(36).fill(0);
for(let i=0;i<6;i++)for(let j=0;j<6;j++)for(let a=0;a<3;a++)for(let b=0;b<3;b++)if(tri[a].includes(i)&&tri[b].includes(j))constraint[6*i+j]^=1<<(3*a+b);
let block=Array(36).fill(-1), cell=Array(36).fill(-1);
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let i=0;i<2;i++)for(let j=0;j<2;j++){let k=6*M[a][i]+M[b][j];block[k]=3*a+b;cell[k]=2*i+j;}
let result=[];let masks=Array(9).fill(0),path=[];
function dfs(start,left,syndrome){
  if(!left){if(syndrome!==0)return; if(masks.some(m=>![0,6,9,7,11,13,14,15].includes(m)))return;
    result[result.length-1].count++;if(result[result.length-1].examples.length<1000)result[result.length-1].examples.push(path.map(k=>[P[k/6|0],P[k%6]]));return;}
 for(let k=start;k<=36-left;k++){masks[block[k]]|=1<<cell[k];path.push(k);dfs(k+1,left-1,syndrome^constraint[k]);path.pop();masks[block[k]]^=1<<cell[k];}
}
for(let n=1;n<=6;n++){result.push({n,count:0,examples:[]});dfs(0,n,0)}
function perms(a){if(a.length===0)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(z=>[x,...z]));}
let expected=new Set(perms([0,1,2,3]).map(p=>P.map((e,i)=>{let c=[0,1,2,3].filter(v=>!e.map(j=>p[j]).includes(v));return 6*i+P.findIndex(q=>q.every((v,j)=>v===c[j]))}).join(",")));
let actual=new Set(result[5].examples.map(z=>z.map(([p,q])=>6*P.findIndex(e=>String(e)===String(p))+P.findIndex(e=>String(e)===String(q))).join(",")));
if(expected.size!==24||actual.size!==24||[...actual].some(x=>!expected.has(x)))throw Error("classification failed");
return {counts:result.map(r=>r.count),expected:expected.size,actual:actual.size};
// output {"counts":[0,0,0,0,0,24],"expected":24,"actual":24}
}

function replay1() {

const P=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],M=[[0,5],[1,4],[2,3]],tri=[[0,1,3],[0,2,4],[1,2,5]];
const cell=Array.from({length:9},()=>[]);
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let i=0;i<2;i++)for(let j=0;j<2;j++){
 let x=M[a][i], y=M[b][j], syndrome=0,cover=0;
 for(let h=0;h<3;h++)for(let k=0;k<3;k++)if(tri[h].includes(x)&&tri[k].includes(y))syndrome^=1<<(3*h+k);
 for(let u of P[x])for(let v of P[y])cover|=1<<(4*u+v);
 cell[3*a+b].push({syndrome,cover,index:6*x+y});
}
let choices=cell.map(c=>[0,6,9,7,11,13,14,15].map(m=>{
 let n=0,syndrome=0,cover=0,indices=[];
 for(let k=0;k<4;k++)if(m&(1<<k)){n++;syndrome^=c[k].syndrome;cover|=c[k].cover;indices.push(c[k].index)}
 return {m,n,syndrome,cover,indices}
}));
let result=Array.from({length:11},(_,n)=>({n,all:0,covered:0,examples:[]}));
function dfs(b,n,s,c,indices){
 if(b===9){if(s!==0)return;let r=result[n];r.all++;if(c===65535){r.covered++;if(r.examples.length<2)r.examples.push([...indices].sort((a,b)=>a-b));}return}
 for(let q of choices[b])if(n+q.n<=10)dfs(b+1,n+q.n,s^q.syndrome,c|q.cover,indices.concat(q.indices));
}
dfs(0,0,0,0,[]);
function assert(x){if(!x)throw Error("failed")}
assert(result[6].all===24&&result[6].covered===0);
return result;
// output [{"n":0,"all":1,"covered":0,"examples":[]},{"n":1,"all":0,"covered":0,"examples":[]},{"n":2,"all":0,"covered":0,"examples":[]},{"n":3,"all":0,"covered":0,"examples":[]},{"n":4,"all":0,"covered":0,"examples":[]},{"n":5,"all":0,"covered":0,"examples":[]},{"n":6,"all":24,"covered":0,"examples":[]},{"n":7,"all":0,"covered":0,"examples":[]},{"n":8,"all":108,"covered":36,"examples":[[13,14,15,16,19,20,21,22],[12,14,15,17,18,20,21,23]]},{"n":9,"all":0,"covered":0,"examples":[]},{"n":10,"all":288,"covered":144,"examples":[[3,10,12,14,15,20,21,23,25,32],[3,10,12,13,16,19,22,23,25,32]]}]
}

function replay2() {

const P=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],M=[[0,5],[1,4],[2,3]],tri=[[0,1,3],[0,2,4],[1,2,5]];
const cell=Array.from({length:9},()=>[]);
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let i=0;i<2;i++)for(let j=0;j<2;j++){
 let x=M[a][i], y=M[b][j], syndrome=0,cover=0;
 for(let h=0;h<3;h++)for(let k=0;k<3;k++)if(tri[h].includes(x)&&tri[k].includes(y))syndrome^=1<<(3*h+k);
 for(let u of P[x])for(let v of P[y])cover|=1<<(4*u+v);
 cell[3*a+b].push({syndrome,cover,index:6*x+y});
}
let choices=cell.map(c=>[0,6,9,7,11,13,14,15].map(m=>{
 let n=0,syndrome=0,cover=0,indices=[];
 for(let k=0;k<4;k++)if(m&(1<<k)){n++;syndrome^=c[k].syndrome;cover|=c[k].cover;indices.push(c[k].index)}
 return {m,n,syndrome,cover,indices}
}));
let result=Array.from({length:11},(_,n)=>({n,all:0,covered:0,examples:[]}));
function dfs(b,n,s,c,indices){
 if(b===9){if(s!==0)return;let r=result[n];r.all++;if(c===65535){r.covered++;if(r.examples.length<1000)r.examples.push([...indices].sort((a,b)=>a-b));}return}
 for(let q of choices[b])if(n+q.n<=10)dfs(b+1,n+q.n,s^q.syndrome,c|q.cover,indices.concat(q.indices));
}
dfs(0,0,0,0,[]);
function assert(x){if(!x)throw Error("failed")}
assert(result[6].all===24&&result[6].covered===0);

function match(i){return [0,1,2,2,1,0][i]}
function key(z){return [...z].sort((a,b)=>a-b).join(",")}
let pure8=new Set();
for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)pure8.add(key([...cell[a],...cell[b]].map(x=>x.index)));
assert(pure8.size===36);
assert(result[8].examples.length===36&&result[8].examples.every(z=>pure8.has(key(z))));
let expected10= new Set(result[10].examples.map(key));
let base=result[10].examples[0];
function perms(a){if(a.length===0)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(z=>[x,...z]));}
let p=perms([0,1,2,3]);let remap=p.map(q=>P.map(e=>P.findIndex(f=>f.every((x,i)=>x===e.map(j=>q[j]).sort((a,b)=>a-b)[i]))));let orbit=new Set();
for(let u of remap)for(let v of remap)orbit.add(key(base.map(k=>6*u[k/6|0]+v[k%6])));
return {counts:result.map(({n,all,covered})=>({n,all,covered})),exact8: pure8.size,tenExpected:expected10.size,tenOrbit:orbit.size,tenOrbitContained:[...orbit].every(k=>expected10.has(k)),tenBase:base};
// {"counts":[{"n":0,"all":1,"covered":0},{"n":1,"all":0,"covered":0},{"n":2,"all":0,"covered":0},{"n":3,"all":0,"covered":0},{"n":4,"all":0,"covered":0},{"n":5,"all":0,"covered":0},{"n":6,"all":24,"covered":0},{"n":7,"all":0,"covered":0},{"n":8,"all":108,"covered":36},{"n":9,"all":0,"covered":0},{"n":10,"all":288,"covered":144}],"exact8":36,"tenExpected":144,"tenOrbit":144,"tenOrbitContained":true,"tenBase":[3,10,12,14,15,20,21,23,25,32]}
}

function replay3() {

const P=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],M=[[0,5],[1,4],[2,3]],tri=[[0,1,3],[0,2,4],[1,2,5]];
const cell=Array.from({length:9},()=>[]);
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let i=0;i<2;i++)for(let j=0;j<2;j++){
 let x=M[a][i], y=M[b][j], syndrome=0,cover=0;
 for(let h=0;h<3;h++)for(let k=0;k<3;k++)if(tri[h].includes(x)&&tri[k].includes(y))syndrome^=1<<(3*h+k);
 for(let u of P[x])for(let v of P[y])cover|=1<<(4*u+v);
 cell[3*a+b].push({syndrome,cover,index:6*x+y});
}
let choices=cell.map(c=>[0,6,9,7,11,13,14,15].map(m=>{
 let n=0,syndrome=0,cover=0,indices=[];
 for(let k=0;k<4;k++)if(m&(1<<k)){n++;syndrome^=c[k].syndrome;cover|=c[k].cover;indices.push(c[k].index)}
 return {m,n,syndrome,cover,indices}
}));
let result=Array.from({length:13},(_,n)=>({n,all:0,covered:0,nearCovered:0,examples:[]}));
function dfs(b,n,s,c,indices){
 if(b===9){if(s!==0)return;let r=result[n];r.all++;if(c===65535){r.covered++;
 let good=true;
 for(let i=0;i<4;i++)for(let j=0;j<4;j++){
  let rm=0,cm=0;
  for(let k of indices){let a=P[k/6|0],b=P[k%6];if(a.includes(i)&&b.includes(j)){rm|=1<<a.find(x=>x!==i);cm|=1<<b.find(x=>x!==j)}}
  if(!(rm&(rm-1))||!(cm&(cm-1)))good=false;
 }
 if(good)r.nearCovered++;
 if(good&&r.examples.length<1000)r.examples.push([...indices].sort((a,b)=>a-b));}return}
 for(let q of choices[b])if(n+q.n<=12)dfs(b+1,n+q.n,s^q.syndrome,c|q.cover,indices.concat(q.indices));
}
dfs(0,0,0,0,[]);
function assert(x){if(!x)throw Error("failed")}
assert(result[6].all===24&&result[6].covered===0);

function perms(a){if(a.length===0)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(z=>[x,...z]))}
const remap=perms([0,1,2,3]).map(q=>P.map(e=>P.findIndex(f=>f.every((x,i)=>x===e.map(j=>q[j]).sort((a,b)=>a-b)[i]))));
const key=z=>[...z].sort((a,b)=>a-b).join(",");
const seen=new Set(),orbits=[];
for(let z of result[12].examples){if(seen.has(key(z)))continue;
 const orbit=new Set();for(const u of remap)for(const v of remap)orbit.add(key(z.map(k=>6*u[k/6|0]+v[k%6])));
 for(const q of orbit)seen.add(q);
 orbits.push({base:z,orbit:orbit.size});
}
const expected=new Set(result[12].examples.map(key));
assert(expected.size===72&&seen.size===72&&[...seen].every(k=>expected.has(k)));
return {counts:result.map(({n,all,covered,nearCovered})=>({n,all,covered,nearCovered})),orbits};
// [{"n":0,"all":1,"covered":0,"nearCovered":0,"examples":[]},{"n":1,"all":0,"covered":0,"nearCovered":0,"examples":[]},{"n":2,"all":0,"covered":0,"nearCovered":0,"examples":[]},{"n":3,"all":0,"covered":0,"nearCovered":0,"examples":[]},{"n":4,"all":0,"covered":0,"nearCovered":0,"examples":[]},{"n":5,"all":0,"covered":0,"nearCovered":0,"examples":[]},{"n":6,"all":24,"covered":0,"nearCovered":0,"examples":[]},{"n":7,"all":0,"covered":0,"nearCovered":0,"examples":[]},{"n":8,"all":108,"covered":36,"nearCovered":18,"examples":[[8,9,13,16,19,22,26,27],[8,9,12,17,18,23,26,27]]},{"n":9,"all":0,"covered":0,"nearCovered":0,"examples":[]},{"n":10,"all":288,"covered":144,"nearCovered":0,"examples":[]},{"n":11,"all":0,"covered":0,"nearCovered":0,"examples":[]},{"n":12,"all":696,"covered":456,"nearCovered":72,"examples":[[2,3,10,11,13,17,18,22,24,25,32,33],[2,3,10,11,12,16,19,23,24,25,32,33]]},{"n":13,"all":1728,"covered":1728,"nearCovered":0,"examples":[]},{"n":14,"all":1656,"covered":1656,"nearCovered":792,"examples":[[3,8,9,10,13,16,17,18,19,22,25,26,27,32],[3,7,8,9,12,13,16,19,22,23,26,27,28,32]]},{"n":15,"all":144,"covered":144,"nearCovered":144,"examples":[[2,3,6,10,11,13,16,17,18,19,23,24,25,28,32],[2,3,6,7,11,12,13,16,18,22,23,25,28,29,32]]},{"n":16,"all":4302,"covered":4302,"nearCovered":2142,"examples":[[8,9,12,13,14,15,16,17,18,19,20,21,22,23,26,27],[7,10,12,13,14,15,16,17,18,19,20,21,22,23,25,28]]},{"n":17,"all":13824,"covered":13824,"nearCovered":4608,"examples":[[3,8,9,10,12,13,15,17,19,20,21,22,23,25,26,27,32],[3,8,9,10,12,14,16,17,19,20,21,22,23,25,26,27,32]]},{"n":18,"all":11200,"covered":10800,"nearCovered":6912,"examples":[[6,7,9,10,11,12,13,15,16,17,20,21,22,23,24,25,26,27],[6,7,9,10,11,14,15,16,17,18,19,21,22,23,24,25,26,27]]},{"n":19,"all":8640,"covered":8640,"nearCovered":6336,"examples":[[2,3,6,7,9,10,11,15,16,17,18,19,20,22,23,24,25,26,32],[2,3,6,7,8,10,11,14,16,17,18,19,21,22,23,24,25,27,32]]},{"n":20,"all":21744,"covered":21600,"nearCovered":19152,"examples":[[3,6,7,8,9,10,11,12,13,15,16,17,18,20,21,22,24,25,26,32],[3,6,7,8,9,10,11,12,13,15,16,17,19,20,21,23,24,25,26,32]]}]
// {"counts":[{"n":0,"all":1,"covered":0,"nearCovered":0},{"n":1,"all":0,"covered":0,"nearCovered":0},{"n":2,"all":0,"covered":0,"nearCovered":0},{"n":3,"all":0,"covered":0,"nearCovered":0},{"n":4,"all":0,"covered":0,"nearCovered":0},{"n":5,"all":0,"covered":0,"nearCovered":0},{"n":6,"all":24,"covered":0,"nearCovered":0},{"n":7,"all":0,"covered":0,"nearCovered":0},{"n":8,"all":108,"covered":36,"nearCovered":18},{"n":9,"all":0,"covered":0,"nearCovered":0},{"n":10,"all":288,"covered":144,"nearCovered":0},{"n":11,"all":0,"covered":0,"nearCovered":0},{"n":12,"all":696,"covered":456,"nearCovered":72}],"orbits":[{"base":[2,3,10,11,13,17,18,22,24,25,32,33],"orbit":72}]}
}

const sparse=replay0(), cover=replay1(), classify=replay2(), near=replay3();
assert.deepEqual(sparse.counts,[0,0,0,0,0,24]); assert.equal(sparse.actual,24); assert.equal(sparse.expected,24);
assert.deepEqual(cover.map(x=>x.all),[1,0,0,0,0,0,24,0,108,0,288]);
assert.deepEqual(cover.map(x=>x.covered),[0,0,0,0,0,0,0,0,36,0,144]);
assert.equal(classify.exact8,36); assert.equal(classify.tenOrbit,144); assert.equal(classify.tenOrbitContained,true);
assert.deepEqual(near.counts.map(x=>x.all),[1,0,0,0,0,0,24,0,108,0,288,0,696]);
assert.deepEqual(near.counts.map(x=>x.nearCovered),[0,0,0,0,0,0,0,0,18,0,0,0,72]);
assert.deepEqual(near.orbits,[{base:[2,3,10,11,13,17,18,22,24,25,32,33],orbit:72}]);
console.log(JSON.stringify({sparse,cover,classify,near,status:'PASS'}));

// Extend the support classification to weight 13 and verify the signed-anchor rank certificate.
function replay4(){

const P=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],M=[[0,5],[1,4],[2,3]],tri=[[0,1,3],[0,2,4],[1,2,5]];
const cell=Array.from({length:9},()=>[]);
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let i=0;i<2;i++)for(let j=0;j<2;j++){
 let x=M[a][i], y=M[b][j], syndrome=0,cover=0;
 for(let h=0;h<3;h++)for(let k=0;k<3;k++)if(tri[h].includes(x)&&tri[k].includes(y))syndrome^=1<<(3*h+k);
 for(let u of P[x])for(let v of P[y])cover|=1<<(4*u+v);
 cell[3*a+b].push({syndrome,cover,index:6*x+y});
}
let choices=cell.map(c=>[0,6,9,7,11,13,14,15].map(m=>{
 let n=0,syndrome=0,cover=0,indices=[];
 for(let k=0;k<4;k++)if(m&(1<<k)){n++;syndrome^=c[k].syndrome;cover|=c[k].cover;indices.push(c[k].index)}
 return {m,n,syndrome,cover,indices}
}));
let result=Array.from({length:14},(_,n)=>({n,all:0,covered:0,nearCovered:0,examples:[]}));
function dfs(b,n,s,c,indices){
 if(b===9){if(s!==0)return;let r=result[n];r.all++;if(c===65535){r.covered++;
 let good=true;
 for(let i=0;i<4;i++)for(let j=0;j<4;j++){
  let rm=0,cm=0;
  for(let k of indices){let a=P[k/6|0],b=P[k%6];if(a.includes(i)&&b.includes(j)){rm|=1<<a.find(x=>x!==i);cm|=1<<b.find(x=>x!==j)}}
  if(!(rm&(rm-1))||!(cm&(cm-1)))good=false;
 }
 if(good)r.nearCovered++;
 if(good&&r.examples.length<2)r.examples.push([...indices].sort((a,b)=>a-b));}return}
 for(let q of choices[b])if(n+q.n<=13)dfs(b+1,n+q.n,s^q.syndrome,c|q.cover,indices.concat(q.indices));
}
dfs(0,0,0,0,[]);
function assert(x){if(!x)throw Error("failed")}
assert(result[6].all===24&&result[6].covered===0);
return result;
// [{"n":0,"all":1,"covered":0,"nearCovered":0,"examples":[]},{"n":1,"all":0,"covered":0,"nearCovered":0,"examples":[]},{"n":2,"all":0,"covered":0,"nearCovered":0,"examples":[]},{"n":3,"all":0,"covered":0,"nearCovered":0,"examples":[]},{"n":4,"all":0,"covered":0,"nearCovered":0,"examples":[]},{"n":5,"all":0,"covered":0,"nearCovered":0,"examples":[]},{"n":6,"all":24,"covered":0,"nearCovered":0,"examples":[]},{"n":7,"all":0,"covered":0,"nearCovered":0,"examples":[]},{"n":8,"all":108,"covered":36,"nearCovered":18,"examples":[[8,9,13,16,19,22,26,27],[8,9,12,17,18,23,26,27]]},{"n":9,"all":0,"covered":0,"nearCovered":0,"examples":[]},{"n":10,"all":288,"covered":144,"nearCovered":0,"examples":[]},{"n":11,"all":0,"covered":0,"nearCovered":0,"examples":[]},{"n":12,"all":696,"covered":456,"nearCovered":72,"examples":[[2,3,10,11,13,17,18,22,24,25,32,33],[2,3,10,11,12,16,19,23,24,25,32,33]]},{"n":13,"all":1728,"covered":1728,"nearCovered":0,"examples":[]},{"n":14,"all":1656,"covered":1656,"nearCovered":792,"examples":[[3,8,9,10,13,16,17,18,19,22,25,26,27,32],[3,7,8,9,12,13,16,19,22,23,26,27,28,32]]},{"n":15,"all":144,"covered":144,"nearCovered":144,"examples":[[2,3,6,10,11,13,16,17,18,19,23,24,25,28,32],[2,3,6,7,11,12,13,16,18,22,23,25,28,29,32]]},{"n":16,"all":4302,"covered":4302,"nearCovered":2142,"examples":[[8,9,12,13,14,15,16,17,18,19,20,21,22,23,26,27],[7,10,12,13,14,15,16,17,18,19,20,21,22,23,25,28]]},{"n":17,"all":13824,"covered":13824,"nearCovered":4608,"examples":[[3,8,9,10,12,13,15,17,19,20,21,22,23,25,26,27,32],[3,8,9,10,12,14,16,17,19,20,21,22,23,25,26,27,32]]},{"n":18,"all":11200,"covered":10800,"nearCovered":6912,"examples":[[6,7,9,10,11,12,13,15,16,17,20,21,22,23,24,25,26,27],[6,7,9,10,11,14,15,16,17,18,19,21,22,23,24,25,26,27]]},{"n":19,"all":8640,"covered":8640,"nearCovered":6336,"examples":[[2,3,6,7,9,10,11,15,16,17,18,19,20,22,23,24,25,26,32],[2,3,6,7,8,10,11,14,16,17,18,19,21,22,23,24,25,27,32]]},{"n":20,"all":21744,"covered":21600,"nearCovered":19152,"examples":[[3,6,7,8,9,10,11,12,13,15,16,17,18,20,21,22,24,25,26,32],[3,6,7,8,9,10,11,12,13,15,16,17,19,20,21,23,24,25,26,32]]}]
}
const thirteen=replay4();
assert.equal(thirteen[13].all,1728); assert.equal(thirteen[13].covered,1728); assert.equal(thirteen[13].nearCovered,0);
const ep=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const support=[2,3,10,11,13,17,18,22,24,25,32,33];
const anchors=[0,1,2,3,4,10,6,7,8,9,11,12];
const mat=anchors.map(a=>support.map(z=>BigInt(ep[Math.floor(z/6)].includes(Math.floor(a/4)) && ep[z%6].includes(a%4))));
function bareiss(A){let sign=1n,prev=1n; const B=A.map(r=>r.slice()), n=B.length; for(let k=0;k<n-1;k++){let p=k;while(p<n&&B[p][k]===0n)p++;if(p===n)return 0n;if(p!==k){[B[p],B[k]]=[B[k],B[p]];sign=-sign}const pivot=B[k][k]; for(let i=k+1;i<n;i++){for(let j=k+1;j<n;j++){const num=pivot*B[i][j]-B[i][k]*B[k][j]; assert.equal(num%prev,0n);B[i][j]=num/prev;} B[i][k]=0n;}prev=pivot;}return sign*B[n-1][n-1];}
const det=bareiss(mat); assert.equal(det,-16n);
console.log(JSON.stringify({weight13:thirteen[13],anchorMinorDeterminant:det.toString(),status:'PASS'}));
