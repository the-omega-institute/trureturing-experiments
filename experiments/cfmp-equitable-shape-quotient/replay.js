// Exact finite certificate: all geometry invoked only by written equitable theorem.
const assert=(q,m)=>{if(!q)throw Error(m)};
const base=[[2,2,0,3,[1,2,3,0]],[1,2,3,0,[1,3,0,2]],[2,3,0,0,[3,1,2,0]],[3,3,1,1,[0,3,2,1]],[3,1,0,1,[0,1,3,2]],[2,0,0,2,[2,0,3,1]],[1,0,3,2,[2,0,3,1]],[2,1,1,3,[1,3,0,2]]], shifts=[[2,1,0],[0,2,1],[1,2,0],[2,0,1],[2,1,0],[0,1,2],[0,2,1],[1,2,0]];
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]], n=12;
const idx=(a,b)=>E.findIndex(e=>e.includes(a)&&e.includes(b));
const F=base.flatMap(([t,f,s,g,q],i)=>shifts[i].map((v,k)=>[4*k+t,f,4*v+s,g,q]));
function perms(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[x,...p]))}
const P=perms([0,1,2,3]),odd=p=>p.reduce((s,a,i)=>s+p.slice(i+1).filter(b=>a>b).length,0)%2===1;
const arr=n=>Array.from({length:n},(_,i)=>i), find=(p,i)=>p[i]===i?i:p[i]=find(p,p[i]),join=(p,i,j)=>p[find(p,i)]=find(p,j);
const p=arr(12*n),v=arr(4*n),cell=arr(n),m=Array.from({length:n},()=>[]),endAdj=Array.from({length:12*n},()=>[]);
for(const [t,f,s,g,q] of F){assert(q[f]===g&&odd(q)&&!m[t][f]&&!m[s][g],"face matching");m[t][f]=[s,g,q];m[s][g]=[t,f,q.map((_,i)=>q.indexOf(i))];join(cell,t,s);
 for(let a=0;a<4;a++)if(a!==f)join(v,4*t+a,4*s+q[a]);
 E.forEach(([a,b],i)=>{if(a===f||b===f)return;let j=idx(q[a],q[b]),rev=Number(q[a]>q[b]);for(let d=0;d<2;d++){let A=12*t+2*i+d,B=12*s+2*j+(d^rev);join(p,A,B);endAdj[A].push(B);endAdj[B].push(A)}})}
assert(m.every(x=>x.length===4&&x.every(Boolean))&&endAdj.every(a=>a.length===2),"complete faces/end stars");
assert(new Set(cell.map((_,i)=>find(cell,i))).size===1&&new Set(v.map((_,i)=>find(v,i))).size===1,"connected dual/link");
let map=new Map,deg=[],rows=[];for(let i=0;i<6*n;i++){let a=find(p,2*i),b=find(p,2*i+1);assert(a!==b,"edge reversal");let k=Math.min(a,b);if(!map.has(k))map.set(k,map.size);let j=map.get(k);if(i%6===0)rows.push([]);rows.at(-1).push(j);deg[j]=(deg[j]||0)+1}
assert(JSON.stringify(rows)===JSON.stringify([[0,1,2,3,2,2],[3,2,3,3,3,0],[2,3,1,2,0,2],[3,2,0,3,3,3],[4,4,2,3,2,2],[3,2,3,3,3,1],[2,3,4,2,4,2],[3,2,4,3,3,3],[1,0,2,3,2,2],[3,2,3,3,3,4],[2,3,0,2,1,2],[3,2,1,3,3,3]]),"owner rows");
assert(deg.join()==="6,6,24,30,6","degrees");
assert(new Set(p.map((_,i)=>find(p,i))).size===10,"link vertices");
assert(10-3*4*n/2+4*n===-14,"Euler");
// strict equal-share in pi units; denominator 60.
let mx=0;for(let r of rows)for(let a=0;a<4;a++){let s=E.reduce((z,e,i)=>z+(e.includes(a)?120/deg[r[i]]:0),0);mx=Math.max(mx,s);assert(Number.isInteger(s)&&s<60,"strict corner")}
// Canonical block shape and all local stabilizer orbits, exact equitable literal incidence.
const block=[0,0,1,2,0],members=[[0,1,4],[2],[3]],classes=new Map;
for(const r of rows){let opts=P.map(q=>E.map(([a,b])=>block[r[idx(q[a],q[b])]]).join(""));let key=opts.slice().sort()[0],q=P[opts.indexOf(key)];if(!classes.has(key))classes.set(key,[]);classes.get(key).push(E.map(([a,b])=>r[idx(q[a],q[b])]))}
assert(classes.size===2&&[...classes.values()].every(c=>c.length===6),"shape copies");
let orbitChecks=0,budgetChecks=0;for(const [key,C] of classes){let L=[...key].map(Number),stab=P.filter(q=>E.every(([a,b],i)=>L[idx(q[a],q[b])]===L[i])),seen=new Set;
 for(let j=0;j<6;j++){if(seen.has(j))continue;let [a,b]=E[j],J=[...new Set(stab.map(q=>idx(q[a],q[b])))];J.forEach(i=>seen.add(i));let counts=members[L[j]].map(e=>C.reduce((s,r)=>s+J.filter(i=>r[i]===e).length,0));assert(counts.every(c=>c===counts[0]),"equitable");orbitChecks++}
 for(let i=0;i<3;i++){let pair=[i,i+3];if(stab.some(q=>pair.some(j=>{let [a,b]=E[j];return !pair.includes(idx(q[a],q[b]))})))continue;let budget=members.map((A,b)=>C.length*pair.filter(j=>L[j]===b).length/A.length);assert(budget.every(Number.isInteger)&&budget.some(c=>c>2),"flat exceeds");budgetChecks++}
 console.log("shape",key,"stabilizer",stab.length,"canonical",C);
}
// Enumerate ALL marked simplicial automorphisms by image of tetrahedron0 + local vertex permutation.
let count=0;for(let s0=0;s0<n;s0++)for(let q0 of P){let A=[[s0,q0]],stack=[0],valid=true;while(stack.length&&valid){let t=stack.pop(),[s,q]=A[t];for(let f=0;f<4;f++){let [u,g,p]=m[t][f],[v,h,r]=m[s][q[f]],k=p.map((_,i)=>r[q[p.indexOf(i)]]);if(A[u]){if(A[u][0]!==v||A[u][1].join()!==k.join()){valid=false;break}}else{A[u]=[v,k];stack.push(u)}}}if(valid&&A.length===n&&new Set(A.map(a=>a[0])).size===n){assert(A.every(([s,q],t)=>s===t&&q.join()==="0,1,2,3"),"nontrivial automorphism");count++}}
assert(count===1,"identity only");
// The local three-block shape 012222 is not ruled out by earlier cross-safe tests:
const [r,a,b,o,c,d]=[100n,3n,2n,2n,2n,2n];
const N=a*b+c*d+r*(a*c+b*d)-(r*r-1n)*o;
const D1=r*r+a*a+d*d+2n*r*a*d-1n,D2=r*r+b*b+c*c+2n*r*b*c-1n;
assert(N<0n&&N*N>D1*D2,"actual potentially flat local packet");
console.log("local raw flat certificate",String(N),String(D1),String(D2),String(N*N-D1*D2));
console.log("PASS", {deg,mx,denominator:60,orbitChecks,budgetChecks,automorphismSeeds:24*n,count,chi:-14});
