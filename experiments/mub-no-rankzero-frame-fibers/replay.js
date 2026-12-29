function assert(x,m){if(!x)throw Error(m)}
const mod=x=>((x%3)+3)%3;
function key(a){return a.join(",")}
let chars=[];for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++)for(let d=0;d<3;d++)chars.push([a,b,c,d]);
let reps=new Set,counts={};for(let v of chars){let orbit=new Set;for(let r=0;r<3;r++)for(let s=0;s<3;s++)for(let t=0;t<3;t++)orbit.add(key([mod(v[0]+r+s),mod(v[1]+r-s),mod(v[2]+r+t),mod(v[3]+r-t)])); assert(orbit.size===27,"character gauge free");let rep=[...orbit].sort()[0];reps.add(rep);counts[rep]=(counts[rep]||0)+1;assert([...orbit].every(k=>{let w=k.split(",").map(Number);return mod(w[0]+w[1]-w[2]-w[3])===mod(v[0]+v[1]-v[2]-v[3])}),"invariant")}
assert(reps.size===3 && Object.values(counts).every(n=>n===27),"three residual chars");
let labels=new Set;for(let bits=0;bits<16;bits++)for(let r=0;r<3;r++){let k=key([bits,r]),l=key([15-bits,mod(-r)]);assert(k!==l,"free simultaneous conjugation");labels.add([k,l].sort()[0])}assert(labels.size===24,"24 formal cosets");
// Exact F3 exponent arithmetic for constant-mass cubic chirps.
// The sum of 3 cubic roots vanishes iff the exponents are all distinct.
const zeroSum=e=>new Set(e.map(mod)).size===3;
function corr(a,b){return a.map((v,i)=>mod(v-b[(i+1)%3]))}
function add(a,b){return a.map((v,i)=>mod(v+b[i]))}
function neg(a){return a.map(v=>mod(-v))}
const chirp=(e,k)=>[0,1,2].map(i=>mod(e*i*i+k*i));
let total=0,rank0=0,rank0Compatible=0,example=null,compatibleExample=null;
for(let e1 of [1,2])for(let e2 of [1,2])for(let e3 of [1,2])for(let e4 of [1,2])for(let k1=0;k1<3;k1++)for(let k2=0;k2<3;k2++)for(let k3=0;k3<3;k3++)for(let k4=0;k4<3;k4++){
 let a=chirp(e1,k1),b=chirp(e2,k2),c=chirp(e3,k3),d=chirp(e4,k4);
 assert([a,b,c,d].every(w=>zeroSum(corr(w,w))),"each flat");
 let L=b.map((v,i)=>mod(v+a[(i+1)%3])),M=a.map((v,i)=>mod(v+b[(i+1)%3])),X=d.map((v,i)=>mod(-v-c[(i+1)%3])),Y=c.map((v,i)=>mod(-v-d[(i+1)%3]));
 total++;if([add(L,X),add(L,Y),add(M,X),add(M,Y)].every(zeroSum)){rank0++;if(!example)example={a,b,c,d};let F=add(neg(a),c),G=add(b,neg(d)),H=add(neg(a),d),K=add(b,neg(c));let balanced=(xs)=>{let n=[0,0,0];for(let x of xs)n[mod(x)]++;return n[0]===n[1]&&n[1]===n[2]};if(balanced([...corr(F,F),...corr(G,G)])&&balanced([...corr(H,H),...corr(K,K)])){rank0Compatible++;compatibleExample={a,b,c,d}}}
}
console.log(JSON.stringify({characterPanels:chars.length,orbitSize:27,residual:reps.size,conjugateOrbits:labels.size,constantChirpPanels:total,rank0,rank0Compatible,example,compatibleExample}));
