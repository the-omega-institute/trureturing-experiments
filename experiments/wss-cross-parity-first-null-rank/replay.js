// Exact finite rational rank witness mod fixed auxiliary q=1000003.
// Integer products never exceed 10^13<2^53; all operations exact.
const q=1000003, md=x=>(x%q+q)%q;
for(let t=2;t*t<=q;t++) if(q%t===0) throw Error('q prime');
function inv(x){let a=md(x),b=q,u=1,v=0;if(!a)throw Error('zero');while(b){let k=Math.floor(a/b);[a,b]=[b,a-k*b];[u,v]=[v,u-k*v]}if(a!==1)throw Error('gcd');return md(u)}
const iv=Array.from({length:500},(_,i)=>i?inv(i):0);
function invsmall(x){return x>0?iv[x]:md(-iv[-x])}
function block(R,e,s){
  // R=4r odd; use integer inequalities only.
  let I=[0];for(let k=1;k<=82;k++)if(4*k<((k+e)%2?2*R:R))I.push(k,-k);
  I.sort((a,b)=>a-b);
  let u=[],w=[];
  for(let i of I){let k=Math.abs(i),U=0,W=0;
    for(let [d,h,sg] of [[3,e?2:1,1],[5,s===1?(e?4:1):(e?2:3),-1]])
      for(let l=1;l<d*k;l++)if((l-d*k-h)%(2*d)===0||(l-d*k+h)%(2*d)===0){
        let a=md(d*iv[l]);U=md(U+sg*a);W=md(W+sg*a*a)
      }
    u.push(U);w.push(md(Math.sign(i)*W))
  }
  // H restricted from reversal-even to positive coordinates, reversal-odd.
  let H=I.map((i,k)=>I.map((j,l)=>i===j?w[k]:md((u[k]-u[l])*invsmall(j-i))));
  let pos=I.filter(i=>i>=0);
  let mat=I.filter(i=>i>0).map(i=>pos.map(j=>md(H[I.indexOf(i)][I.indexOf(j)]+(j?H[I.indexOf(i)][I.indexOf(-j)]:0))));
  let rank=0,piv=[];
  for(let j=0;j<pos.length&&rank<mat.length;j++){
    let k=mat.findIndex((a,k)=>k>=rank&&a[j]);if(k<0)continue;
    [mat[k],mat[rank]]=[mat[rank],mat[k]];
    let v=inv(mat[rank][j]);mat[rank]=mat[rank].map(x=>md(x*v));
    for(let l=0;l<mat.length;l++)if(l!==rank){let v=mat[l][j];mat[l]=mat[l].map((x,k)=>md(x-v*mat[rank][k]))}
    piv.push(j);rank++
  }
  if(rank!==pos.length-1)throw Error('rank');
  const j=pos.findIndex((_,j)=>!piv.includes(j));
  let z=pos.map((_,k)=>j===k?1:0);
  for(let l=0;l<rank;l++)z[piv[l]]=md(-mat[l][j]);
  let full=I.map(i=>z[pos.indexOf(Math.abs(i))]);
  for(let row of H){let sum=row.reduce((a,v,k)=>md(a+v*full[k]),0);if(sum)throw Error('kernel')}
  let M=full.reduce((a,v)=>md(a+v),0), N=full.reduce((a,v,k)=>md(a+v*u[k]),0);
  if(!M&&!N)throw Error('moments');
  return {M,N,rank,size:I.length}
}
let panels=0,blocks=0,totalRank=0,kernelRows=0;
for(let shape of [1,2])for(let R=5;R<164;R+=2){
  // R/4 midpoint of every consecutive half-integer interval in [1,41].
  let e=block(R,0,shape),o=block(R,1,shape);
  if(!md(o.N*e.M-o.M*e.N))throw Error('cross ratio');
  panels++;blocks+=2;totalRank+=e.rank+o.rank;kernelRows+=e.size+o.size
}
if(panels!==160||blocks!==320)throw Error('coverage');
console.log('PASS',JSON.stringify({panels,blocks,totalRank,kernelRows,q}));
