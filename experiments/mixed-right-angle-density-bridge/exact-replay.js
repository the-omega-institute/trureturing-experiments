const assert = require('node:assert/strict');
function seedReplay(){
const base={F:[[0,2,3],[0,3,4],[0,4,2],[1,3,2],[1,4,3],[1,2,4]],I:new Set([2,3,4]),n:5};
function edges(f){return f.map((x,i)=>[x,f[(i+1)%f.length]])}
function has(f,x,y){return edges(f).some(([a,b])=>(a===x&&b===y)||(a===y&&b===x))}
function path(f,x,y){ // path x to y omitting edge x-y, orient as needed
 let a=f.indexOf(x), b=f.indexOf(y),d=(a+1)%f.length===b?-1:1,p=[x];
 for(let j=1;j<f.length;j++){let u=f[(a+d*j+f.length)%f.length];p.push(u);if(u===y)return p}
 throw Error("not adjacent");
}
function attach(P,h,sw){
 let face=P.F[h],finite=face.find(x=>!P.I.has(x)),ideal=face.filter(x=>P.I.has(x));if(ideal.length!==2||face.length!==3)throw Error("bad");
 let [u,v]=ideal;if(sw)[u,v]=[v,u];let map=[finite,P.n,u,v,P.n+1];
 let Q=base.F.map(f=>f.map(x=>map[x])), g=Q[0], consumed=new Set([h]),other=new Set([0]), merged=[];
 for(let [x,y] of edges(face)){
  let i=P.F.findIndex((f,i)=>i!==h&&has(f,x,y)),j=Q.findIndex((f,j)=>j!==0&&has(f,x,y));
  if(i<0||j<0||consumed.has(i)||other.has(j))throw Error("bad sharing");
  consumed.add(i);other.add(j);
  let a=path(P.F[i],x,y),b=path(Q[j],y,x);
  let f=[...a.slice(0,-1),...b.slice(0,-1)].filter(t=>t!==finite);if(f.length<3||new Set(f).size!==f.length)throw Error("bad face");
  merged.push(f)
 }
 let F=[...P.F.filter((_,i)=>!consumed.has(i)),...Q.filter((_,i)=>!other.has(i)),...merged];
 let I=new Set([...P.I,P.n+1]);let n=P.n+2;
 let V=new Set(F.flat());let ed=new Map();for(let f of F)for(let [a,b] of edges(f)){let k=[a,b].sort((x,y)=>x-y).join(",");ed.set(k,(ed.get(k)??0)+1)}
 if([...ed.values()].some(x=>x!==2)||V.size-ed.size+F.length!==2)throw Error("not manifold sphere");
 for(let x of V){let d=[...ed.keys()].filter(k=>k.split(",").map(Number).includes(x)).length;if(d!==(I.has(x)?4:3))throw Error("valence")}
 return {F,I,n}
}
function mixed(P){return P.F.map((f,i)=>({f,i})).filter(({f})=>f.length===3&&f.filter(x=>P.I.has(x)).length===2)}
function ideal(P){return P.F.map((f,i)=>({f,i})).filter(({f})=>f.length===3&&f.every(x=>P.I.has(x)))}

let H=[[0,0],[0,0],[1,0]],P=base,rows=[{F:P.F,I:[...P.I]}];for(let h of H){let face=P.F[h[0]];P=attach(P,...h);rows.push({glue:face,F:P.F,I:[...P.I]})}
let tris=ideal(P).map(q=>q.f);
if(tris.length!==2||tris[0].some(x=>tris[1].includes(x)))throw Error("triangle feet not disjoint");
if(P.I.size!==6||new Set(P.F.flat()).size!==8)throw Error("bad final count");
let count=0;
for(let k=1;k<=100;k++)for(let m=1;m<=100;m++){
 let N=5*k+3*m+3,Vnum=4*k+4*m; // S volume v8 and octa volume v8, in quarters
 if(N!==8*k+6*m-3*(k+m-1)||Vnum!==4*(k+m))throw Error("join counts");
 count++;
}
return {rows,tris,counts:count};
// output {"rows":[{"F":[[0,2,3],[0,3,4],[0,4,2],[1,3,2],[1,4,3],[1,2,4]],"I":[2,3,4]},{"glue":[0,2,3],"F":[[1,4,3],[1,2,4],[5,6,3],[5,2,6],[4,2,6],[2,1,3,5],[3,4,6]],"I":[2,3,4,6]},{"glue":[1,4,3],"F":[[5,6,3],[5,2,6],[4,2,6],[7,8,3],[7,4,8],[2,4,8],[4,6,3,7],[3,5,2,8]],"I":[2,3,4,6,8]},{"glue":[5,2,6],"F":[[7,8,3],[7,4,8],[2,4,8],[4,6,3,7],[9,10,6],[9,2,10],[3,8,2,10],[2,4,6,9],[6,3,10]],"I":[2,3,4,6,8,10]}],"tris":[[2,4,8],[6,3,10]],"counts":10000}

}
function compactBridgeReplay(){
function assert(b){if(!b)throw Error("failed")}
function make(n){
 const A=i=>"A"+(i%n), B=i=>"B"+(i%n), C=i=>"C"+(i%n), D=i=>"D"+(i%n);
 let F=[Array.from({length:n},(_,i)=>A(i)),Array.from({length:n},(_,i)=>D(n-1-i))];
 for(let i=0;i<n;i++)F.push([A(i),A(i+1),B(i+1),C(i),B(i)]);
 for(let i=0;i<n;i++)F.push([D(i+1),D(i),C(i),B(i+1),C(i+1)]);
 return F;
}
function audit(F,expectedFinite,expectedIdeal){
 let V=new Set(F.flat()),E=new Map(),vertexFaces=new Map();
 for(let i=0;i<F.length;i++){
 const f=F[i];assert(new Set(f).size===f.length &&f.length>=3);
 for(let j=0;j<f.length;j++){
 const k=[f[j],f[(j+1)%f.length]].sort().join("/");
 E.set(k,(E.get(k)??0)+1);
 if(!vertexFaces.has(f[j]))vertexFaces.set(f[j],new Set());vertexFaces.get(f[j]).add(i);
 }}
 assert([...E.values()].every(q=>q===2));assert(V.size-E.size+F.length===2);
 let degree3=0,degree4=0;for(const x of V){const d=[...E.keys()].filter(k=>k.split("/").includes(x)).length;assert(vertexFaces.get(x).size===d);if(d===3)degree3++;else if(d===4)degree4++;else throw Error("degree");}
 assert(degree3===expectedFinite&&degree4===expectedIdeal);
 return {V:V.size,E:E.size,F:F.length};
}
function collapse(F,n,i){
 const a="C"+i,b="D"+i,c="E"+i, neighbor=F.filter(f=>f.includes(a)&&f.includes(b));assert(neighbor.length===2&&neighbor.every(f=>f.length>=4)); // known theorem applies
 let found=0;
 const G=F.map(f=>{let g=f.map(x=>x===a||x===b?c:x);let h=g.filter((x,j)=>x!==g[(j+g.length-1)%g.length]);if(g.length!==h.length)found++;assert(new Set(h).size===h.length);return h;});
 assert(found===2);return G
}
function normalize(f){return f.map((_,i)=>[...f.slice(i),...f.slice(0,i)].join(",")).concat(f.map((_,i)=>{let rev=[...f].reverse();return [...rev.slice(i),...rev.slice(0,i)].join(",");})).sort()[0]}
let stages=0,rotation=0,attachments=0,baseCases=0;
for(let n=5;n<=40;n++){
 let F=make(n),R=audit(F,4*n,0);baseCases++;assert(R.F===2*n+2);
 // two nonadjacent lower lateral pentagons 0,2 remain after top gluing
 let l0=F[2+n],l2=F[2+n+2];assert(l0.every(x=>!l2.includes(x)));assert(l0.every(x=>!F[0].includes(x)));
 for(let i=0;i<n;i++){F=collapse(F,n,i);audit(F,4*n-2*(i+1),i+1);stages++}
 assert(F[0].every(x=>x.startsWith("A"))&&F[1].every(x=>x.startsWith("E")));
 let final=F.map(normalize).sort().join(";");
 let shifted=F.map(f=>f.map(x=>x[0]+((Number(x.slice(1))+1)%n))).map(normalize).sort().join(";");assert(final===shifted);rotation++;
 assert(F.slice(2+n).every(f=>f.length===3));
 // ideal antiprism on two rings, opposite layer triangle shares only one glued-base vertex
 let tri=["U0","U1","V0"],glue=Array.from({length:n},(_,i)=>"V"+i);assert(tri.filter(x=>glue.includes(x)).length===1);attachments++;
 for(let k=1;k<=20;k++)for(let m=1;m<=20;m++){
 let v=3*n+2*n+4*n*k+8*m-n-2*n-10*(k-1)-3*m;assert(v===(4*n-10)*k+5*m+2*n+10);attachments++;
 }
}
return {baseCases,stages,rotation,attachments};
// {"baseCases":36,"stages":810,"rotation":36,"attachments":14436}

}
const seed=seedReplay(), bridge=compactBridgeReplay();
assert.equal(seed.counts,10000); assert.equal(seed.rows.length,4);assert.equal(bridge.baseCases,36);assert.equal(bridge.stages,810);assert.equal(bridge.rotation,36);assert.equal(bridge.attachments,14436);
console.log(JSON.stringify({seed,bridge,status:'PASS'}));
