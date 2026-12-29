'use strict';
const assert = require('node:assert/strict');

function displacement(w) {
  const occupied = new Set(), d = [];
  for (const a of w) {
    let k = a;
    while (occupied.has(k)) ++k;
    occupied.add(k);
    d.push(k - a);
  }
  assert.equal(occupied.size, w.length);
  return [d, occupied];
}
const wrap = w => [1, ...w.map(a => a + 1), 1];
const key = w => w.join(',');
function* stirling(n) {
  if (n === 0) { yield []; return; }
  for (const w of stirling(n - 1))
    for (let i = 0; i <= w.length; ++i)
      yield [...w.slice(0, i), n, n, ...w.slice(i)];
}
function graphMoves(w) {
  const n = w.length / 2, intervals = [], out = new Set();
  for (let i = 1; i <= n; ++i) intervals.push([w.indexOf(i), w.lastIndexOf(i) + 1]);
  for (let a = 1; a <= n; ++a)
    for (let b = a+1; b <= n; ++b)
      out.add(key(w.map(x => x===a?b:x===b?a:x)));
  for (const [i,j] of intervals) {
    const block = w.slice(i,j), rest = [...w.slice(0,i), ...w.slice(j)];
    for (let k=0;k<=rest.length;++k)
      out.add(key([...rest.slice(0,k), ...block, ...rest.slice(k)]));
  }
  for (const [i,j] of intervals)
    for (const [k,l] of intervals)
      if(j<=k) out.add(key([...w.slice(0,i), ...w.slice(k,l), ...w.slice(j,k), ...w.slice(i,j), ...w.slice(l)]));
  return out;
}
// Independent fibre search: track multiplicities, open-label stack, occupied
// spots and prescribed displacement prefix directly, not insertion recursion.
function constrained(n,d) {
  const count=Array(n+1).fill(0), stack=[], occ=new Set(), w=[], out=[];
  let visits=0;
  function go() {
    ++visits;
    if(w.length===2*n) {out.push(w.slice());return;}
    for(let a=1;a<=n;++a) {
      if(count[a]===2)continue;
      if(count[a]===1 && stack.at(-1)!==a)continue;
      if(count[a]===0 && stack.length && a<=stack.at(-1))continue;
      let k=a;while(occ.has(k))++k;
      if(k-a!==d[w.length])continue;
      const first=count[a]===0;
      count[a]++;w.push(a);occ.add(k);
      if(first)stack.push(a);else stack.pop();
      go();
      if(first)stack.pop();else stack.push(a);
      count[a]--;w.pop();occ.delete(k);
    }
  }
  go();return {out,visits};
}
const baseA=[1,2,2,3,5,5,4,4,3,1], baseB=[2,5,5,2,1,3,4,4,3,1];
const baseD=[0,0,1,1,0,1,3,4,6,9];
let a=baseA,b=baseB,d=baseD;
const stats=[];
for(let n=5;n<=10;n++) {
  assert.deepEqual(displacement(a)[0],d);assert.deepEqual(displacement(b)[0],d);
  const {out,visits}=constrained(n,d);
  assert.deepEqual(out.map(key).sort(),[key(a),key(b)].sort());
  assert(!graphMoves(a).has(key(b)));assert(!graphMoves(b).has(key(a)));
  let total=0, matches=[];
  if(n<=7) {
    for(const w of stirling(n)) {
      total++;
      const [dw,occupied]=displacement(w);
      assert.equal(Math.min(...occupied),1);assert.equal(Math.max(...occupied),2*n);
      if(key(dw)===key(d))matches.push(key(w));
    }
    assert.deepEqual(matches.sort(),[key(a),key(b)].sort());
  }
  stats.push({n,visits,total,exactFibreSize:out.length});
  a=wrap(a);b=wrap(b);d=[0,...d,2*n+1];
}
console.log(JSON.stringify({status:'PASS',stats},null,2));
