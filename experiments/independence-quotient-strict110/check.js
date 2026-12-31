// Run with node check.js. No dependencies; all computations use exact small integers.
function assert(ok, message) { if (!ok) throw Error(message); }
function eq(a,b) { return JSON.stringify(a) === JSON.stringify(b); }
function combinations(xs,k) {
  if (k===0) return [[]];
  if (xs.length<k) return [];
  const [x,...rest]=xs;
  return combinations(rest,k-1).map(a=>[x,...a]).concat(combinations(rest,k));
}
const labels=Array.from({length:17},(_,i)=>i);
const key=a=>a.join(",");
const rainbow=a=>new Set(a.map(x=>x%4)).size===a.length;
const colex=(a,b)=>{for(let i=a.length-1;i>=0;i--)if(a[i]!==b[i])return a[i]-b[i];return 0;};
const pairs=combinations(labels,2).filter(rainbow).sort(colex);
const fours=combinations(labels,4).filter(rainbow).sort(colex);
assert(pairs.length===108 && fours.length===320,"colored counts");
const s2=new Set(),s3=new Set();
for(let i=0;i<fours.length;i++){
  const m=i+1;
  for(const a of combinations(fours[i],2))s2.add(key(a));
  for(const a of combinations(fours[i],3))s3.add(key(a));
  if(s2.size<=105 || m<=288)assert(s3.size>=m,"shadow bound at prefix "+m);
  if(m===289)assert(s2.size===106,"prefix 289 edges");
}
assert(s2.size===108,"prefix 320 edges");
function B(s){
  const p=new Set(pairs.slice(0,s).map(key));
  return fours.filter(a=>combinations(a,2).every(b=>p.has(key(b)))).length;
}
function U(k){return Math.floor(k/3)*Math.floor((k+1)/3)*Math.floor((k+2)/3);}
function bound(e,maxk){return Array.from({length:maxk},(_,i)=>B(e-i-1)+U(i+1));}
const expected={
  106:[283,274,269,266,264,266,269,274,283,292,288,292],
  107:[292,283,275,270,268,268,270,275,283,292,304,304],
  96:[240,228,220,212,208,208,208,212,220,228,240],
  97:[256,240,229,221,214,212,212,214,221,229,240]
};
for(const e of [106,107,96,97]){
  const result=bound(e,e>=106?12:11);
  assert(eq(result,expected[e]),"deletion bound "+e);
  console.log("deletion bounds",e,result.join(","));
}
function positiveGains(k){
  const out=[];
  for(let a=0;a<=4;a++)for(let b=a;b<=4;b++)for(let c=b;c<=4;c++){
    const d=a*b*c-a*b-a*c-b*c;
    if(a+b+c<=k && d>0)out.push([a,b,c,d]);
  }
  return out;
}
assert(eq(positiveGains(10),[[3,3,4,3]]),"degree-10 gain");
assert(eq(positiveGains(11),[[3,3,4,3],[3,4,4,8]]),"degree-11 gains");
function partite(sizes){
  const parts=sizes.flatMap((size,i)=>Array(size).fill(i));
  const vs=Array.from({length:parts.length},(_,i)=>i);
  const edges=combinations(vs,2).filter(([i,j])=>parts[i]!==parts[j]);
  return {parts,vs,edges};
}
function cliqueCounts(vs,edges){
  const es=new Set(edges.map(key));
  const clique=a=>combinations(a,2).every(b=>es.has(key(b)));
  return [edges.length,combinations(vs,3).filter(clique).length,combinations(vs,4).filter(clique).length];
}
const tests=[
  [[4,4,4,5],106,792,[286,280]],
  [[4,4,4,5],107,48,[295,300]],
  [[3,4,5,5],106,12,[285,275]],
  [[3,4,5,5],107,1,[295,300]]
];
let total=0;
for(const [sizes,target,want,tm] of tests){
  const {vs,edges}=partite(sizes);
  const origDegrees=vs.map(v=>edges.filter(a=>a.includes(v)).length);
  const candidates=edges.filter(a=>a.every(v=>origDegrees[v]>12));
  let count=0;
  for(const removed of combinations(candidates,edges.length-target)){
    const del=new Set(removed.map(key));
    const left=edges.filter(a=>!del.has(key(a)));
    if(vs.some(v=>left.filter(a=>a.includes(v)).length<12))continue;
    const [e,t,m]=cliqueCounts(vs,left);
    assert(e===target && eq([t,m],tm),"degree-12 configuration "+sizes);
    count++;
  }
  assert(count===want,"degree-12 configuration count");
  total+=count;
  console.log("degree-12 configurations",sizes.join(","),target,count,tm.join(","));
}
assert(total===853,"all degree-12 configurations");
const core=partite([4,4,4,4]);
const edges=core.edges.concat([0,1,2,4,5,6,8,9,10,11].map(i=>[i,16]));
const es=new Set(edges.map(key)), counts=[0,0,0,0,0];
for(let mask=0;mask<(1<<17);mask++){
  const chosen=labels.filter(v=>(mask&(1<<v))!==0);
  if(combinations(chosen,2).every(a=>es.has(key(a)))){
    assert(chosen.length<=4,"unexpected K5");
    counts[chosen.length]++;
  }
}
assert(eq(counts,[1,17,106,289,292]),"witness counts");
const n=110, d=counts[4]-counts[3];
assert(n===1+counts[2]+d && d===3,"root/gain");
assert(1-(n-1)-d-counts[4]===-403,"simple root");
console.log("witness core all subsets",1<<17,counts.join(","));
console.log("PASS");
