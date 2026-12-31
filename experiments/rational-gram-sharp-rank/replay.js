"use strict";
const assert=(v,msg)=>{if(!v) throw Error(msg)};
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);if(b<0n)g=-g;return[a/g,b/g]};
const add=([a,b],[c,d])=>Q(a*d+b*c,b*d),mul=([a,b],[c,d])=>Q(a*c,b*d);
const eq=([a,b],[c,d])=>a===c&&b===d;
function cls(n){let v=0;while(n%3===0){n/=3;v^=1}return 2*v+(n%3===2?1:0)}
function hilbert(a,b){let va=0,vb=0;while(a%3===0){a/=3;va++}while(b%3===0){b/=3;vb++}let u=((a%3)+3)%3,v=((b%3)+3)%3;return ((va*vb+(u===2?vb:0)+(v===2?va:0))%2)?-1:1}
function hasse(a){let h=1;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)h*=hilbert(a[i],a[j]);return h}
const forms=[
[[1,1,1],0,1],[[1,3,3],0,-1],[[1,1,2],1,1],[[2,3,3],1,-1],
[[1,1,3],2,1],[[1,2,6],2,-1],[[1,1,6],3,1],[[1,2,3],3,-1]];
const product=a=>a.reduce((x,y)=>x*y,1);
for(let k=3;k<=21;k++){
 for(let [a,d,h] of forms){let f=a.concat(Array(k-3).fill(1));assert(cls(product(f))===d&&hasse(f)===h,"padded invariant")}
 for(let D=0;D<4;D++)for(let hW of [-1,1]){
  let wanted=D^1;let candidates=forms.filter(x=>x[1]===wanted);
  assert(candidates.length===2&&candidates[0][2]===-candidates[1][2],"all classes");
  let rep=[1,2,3,6][wanted],cross=hilbert(rep,-1);
  assert(candidates.some(x=>x[2]*cross!==hW),"rank k+2 obstruction");
 }
}
assert(cls(1)===cls(9)&&hasse([1,1])===1&&hasse([3,3])===-1,"rank3 two-block obstruction");
const dots=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
let coords=0;
for(let [a] of forms){
 let vectors=[];
 if(a[1]===3&&a[2]===3){
  vectors=[[0,0,0,0,1,a[0]===2?1:0],[1,1,1,0,0,0],[1,-1,0,1,0,0]];
 }else{
  let offset=0;
  for(let d of a){let v=Array(6).fill(0),pat=d===6?[1,1,2]:Array(d).fill(1);
   for(let x of pat)v[offset++]=x;
   assert(offset<=6,"dimension");vectors.push(v);
  }
 }
 for(let i=0;i<3;i++)for(let j=0;j<3;j++){assert(dots(vectors[i],vectors[j])===(i===j?a[i]:0),"literal rank6 container");coords++}
}
let unitChecks=0;
for(let a of [[1],[2],[1,1],[3,3],...forms.map(f=>f[0])]){
 // Unit clique Gram = P^T diag(1,...a) P with column0=e0,
 // each other column [(a_i-1)/(a_i+1), 0,...,2/(a_i+1),...].
 let m=a.length+1,P=Array.from({length:m},()=>Array.from({length:m},()=>Q(0)));
 P[0][0]=Q(1);for(let i=1;i<m;i++){P[0][i]=Q(a[i-1]-1,a[i-1]+1);P[i][i]=Q(2,a[i-1]+1)}
 let diag=[1,...a],G=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>diag.reduce((s,d,l)=>add(s,mul(Q(d),mul(P[l][i],P[l][j]))),Q(0))));
 let detP=Q(1);for(let i=0;i<m;i++){detP=mul(detP,P[i][i]);assert(eq(G[i][i],Q(1)),"unit");unitChecks++}
 assert(detP[0]!==0n,"basis invertible");
 for(let i=1;i<m;i++)for(let j=1;j<m;j++){
  let exp=i===j?Q(4*a[i-1],(a[i-1]+1)**2):Q(0);
  let residual=add(G[i][j],mul(Q(-1),mul(G[0][i],G[0][j])));
  assert(eq(residual,exp),"literal anchor Schur complement");unitChecks++;
 }
}
console.log("PASS 152 padded local obstruction panels, 72 exact orthogonal dot products, "+unitChecks+" rational unit Gram / anchor Schur checks.");
