const ck=(x,m)=>{if(!x)throw Error(m||"assert")};
const F=[[1,1],[0,1]],FT=[[1,0],[1,1]],I=[[1,0],[0,1]],H=[[0,1],[1,0]];
const mul=(A,B)=>A.map(r=>[0,1].map(j=>(r[0]&B[0][j])^(r[1]&B[1][j])));
const ev=(a,M,b)=>{let s=0;for(let i=0;i<2;i++)for(let j=0;j<2;j++)s^=(a>>i&1)*M[i][j]*(b>>j&1);return s;};
let good=[],bad=[];
for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<2;c++){
 const A=a?FT:F,B=b?FT:F,C=c?FT:F;ck(JSON.stringify(mul(B,B))===JSON.stringify(I));
 const L=mul(C,mul(B,A)),ok=[1,2,3].every(x=>ev(x,L,x)===1);
 (ok?good:bad).push(""+a+b+c);if(!ok)ck(JSON.stringify(L)===JSON.stringify(H));
}
ck(good.length===6&&bad.join(",")==="010,101","orientation");
let ranks=[];
for(let k=3;k<=40;k++){
 const G=[];
 for(let i=0;i<k;i++)for(let a of [1,2]){
  let r=0n;
  for(let j=0;j<k;j++)if(i!==j)for(let [b,t]of [[1,0],[2,1]]){
   const C=i===0||j===0?I:i<j?F:FT;
   if(ev(a,C,b))r|=1n<<BigInt(2*j+t);
  }
  G.push(r);
 }
 let P=new Map();for(let r of G)while(r){let j=r.toString(2).length-1;if(P.has(j))r^=P.get(j);else{P.set(j,r);break;}}
 const delta=k%3===1?1:0;ck(P.size===2*k-2*delta,"global radical rank");ranks.push([k,P.size]);
 // Analytic prefix recurrence; F inverse is F; N=F FT.
 let ns=0,N=mul(F,FT),act=(M,x)=>(ev(1,M,x)|ev(2,M,x)<<1);
 for(let v0=0;v0<4;v0++){
  let p=0,vs=[v0];for(let i=1;i<k;i++){let q=act(N,p)^act(F,v0);vs.push(p^q);p=q;}
  if(p)continue;
  let bit=0n;for(let i=0;i<k;i++)bit|=BigInt(vs[i])<<BigInt(2*i);
  for(let r of G){let z=r&bit,q=0;while(z){z&=z-1n;q^=1;}ck(q===0);}
  ns++;
 }ck(ns===1<<(2*delta));
}
// Dimension >=3 obstruction already on three basis vectors.
for(let d=0;d<512;d++){
 let C=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>d>>(3*i+j)&1));
 let q=a=>{let z=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++)z^=(a>>i&1)*C[i][j]*(a>>j&1);return z;};
 if([1,2,4,3,5,6].every(a=>q(a)===1))ck(q(7)===0);
}
console.log("PASS exactly transitive orientations",good,bad,"global ranks",JSON.stringify(ranks),"all 512 binary quadratic restrictions");
