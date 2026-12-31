"use strict";
function replay(){

let seed=123456789n;
function rnd(){seed=(1664525n*seed+1013904223n)%4294967296n;return Number(seed);}
const S=[1n,-1n];
const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const matchings=[[[0,1],[2,3]],[[0,2],[1,3]],[[0,3],[1,2]]];
function assert(x){if(!x)throw Error("failed")}
function matmul(A,B){return A.map(r=>Array.from({length:4},(_,j)=>r.reduce((s,x,i)=>s+x*B[i][j],0n)))}
function H(v){let n=v.reduce((s,x)=>s+x*x,0n);return v.map((x,i)=>v.map((y,j)=>(i===j?n:0n)-2n*x*y))}
function witnesses(a){let w=[];for(let m=0;m<8;m++){let s=[1n,...[0,1,2].map(j=>S[(m>>j)&1])];if(a.reduce((u,x,j)=>u+x*s[j],0n)===0n)w.push(s)}return w;}
function abs(x){return x<0n?-x:x}
function prod(a,b){return a.map((x,i)=>x*b[i])}
let P=0,zero=0,adj=0,diag=0,three=0,four=0,glue=0,unique=0,mat=0;
for(let i=0;i<1500;i++){
 let M=H(Array.from({length:4},()=>BigInt(rnd()%13-6)));
 for(let k=0;k<2;k++)M=matmul(M,H(Array.from({length:4},()=>BigInt(rnd()%13-6))));
 let X=M.map(r=>r.map(abs));if(X.some(r=>r.some(x=>x===0n)))continue;mat++;
 let row=new Map(),col=new Map();
 for(const [a,b] of pairs){row.set(a+":"+b,witnesses(prod(X[a],X[b])));col.set(a+":"+b,witnesses(X.map(r=>r[a]*r[b])));}
 for(const rr of matchings)for(const cc of matchings){
  const ww=rr.map(p=>row.get(p.join(":"))).concat(cc.map(p=>col.get(p.join(":"))));
  for(const u of ww[0])for(const v of ww[1])for(const w of ww[2])for(const z of ww[3]){
   const rw=[u,v],cw=[w,z];let D=[],T=[];
   for(let a=0;a<2;a++)for(let b=0;b<2;b++){
    let [i,j]=rr[a],[k,l]=cc[b], r=rw[a][k]*rw[a][l], c=cw[b][i]*cw[b][j];
    let t=X[i][k]*X[i][l]*X[j][k]*X[j][l];
    D.push(2n*(c-r)*t);T.push(t);
   }
   assert(D[0]-D[1]-D[2]+D[3]===0n);P++;
   let bad=D.map((x,i)=>x!==0n?i:-1).filter(i=>i>=0);
   assert(bad.length!==1);
   if(bad.length===0)zero++;
   if(bad.length===2){
    const [a,b]=bad;
    assert(T[a]===T[b]);
    if((a>>1)===(b>>1)){assert(ww[a>>1].length>1);adj++}
    else if((a&1)===(b&1)){assert(ww[2+(a&1)].length>1);adj++}
    else diag++;
   }
   if(bad.length===3)three++;if(bad.length===4)four++;
  }
 }
 // independently reconstruct consistent signs from actual witnesses of M
 const sg=M.map(r=>r.map(x=>x>0n?1n:-1n));
 const G=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>sg[0][0]*sg[i][0]*sg[0][j]*sg[i][j]));
 for(const [a,b] of pairs)assert(X[a].reduce((s,x,k)=>s+G[a][k]*G[b][k]*x*X[b][k],0n)===0n);glue++;
 if([...row.values(),...col.values()].every(w=>w.length===1))unique++;
}
return {mat,P,zero,adj,diag,three,four,glue,unique};

// {"mat":1469,"P":13558,"zero":13316,"adj":146,"diag":56,"three":0,"four":40,"glue":1469,"unique":1465}
}
console.log(JSON.stringify(replay()));
