// Full rational leading square-block rank certificate for actual WSS determinant.
// Fixed auxiliary prime, not a search of actual WSS primes.
const q=1000003, md=x=>(x%q+q)%q;
for(let k=2;k*k<=q;k++)if(q%k===0)throw Error('not prime');
function inv(x){let a=md(x),b=q,u=1,v=0;if(!a)throw Error('zero inverse');
 while(b){let k=Math.floor(a/b);[a,b]=[b,a-k*b];[u,v]=[v,u-k*v]}if(a!==1)throw Error('gcd');return md(u)}
const iv=Array.from({length:10000},(_,i)=>i?inv(i):0);
function nz(x){if(!x||Math.abs(x)>=iv.length||!Number.isInteger(x))throw Error('small denominator');return x>0?iv[x]:-iv[-x]}
function rank(A){let r=0;for(let j=0;j<A[0]?.length&&r<A.length;j++){
 let k=A.findIndex((a,k)=>k>=r&&a[j]);if(k<0)continue;[A[k],A[r]]=[A[r],A[k]];
 let v=inv(A[r][j]);for(let l=j;l<A[r].length;l++)A[r][l]=md(A[r][l]*v);
 for(let i=r+1;i<A.length;i++){let v=A[i][j];if(v)for(let l=j;l<A[i].length;l++)A[i][l]=md(A[i][l]-v*A[r][l])}r++
}return r}
function pole(i,k,d,h){let U=0,W=0;for(let l=1;l*60<d*k;l++)
 if((l-d*i-h)%(2*d)===0||(l-d*i+h)%(2*d)===0){
 let a=md(d*nz(l));U=md(U+a);W=md(W+a*a)}
 return [U,W]
}
function uw(i,k,e,s){let [U,W]=pole(i,k,3,e?2:1),[V,Z]=pole(i,k,5,s===1?(e?4:1):(e?2:3));
 return [md(U-V),md(W-Z)]}
const dist=(x,e)=>Math.min(...Array.from({length:90},(_,k)=>Math.abs(x-(2*k+e)*240)));
const edges=[0,12,20,24,30,36,40,48,60], cache=new Map(),stats={};let panels=0;
for(let s of [1,2])for(let z=0;z<edges.length-1;z++){
 let T=(edges[z]+edges[z+1])/2; // t=T/60
 let cuts=new Set([240,9840]);for(let i=-83;i<=82;i++){
 let v=4*Math.abs(i*60+T)/((i+1)%2?2:1);if(v>240&&v<9840)cuts.add(v)}
 cuts=[...cuts].sort((a,b)=>a-b);if(cuts.length!==122)throw Error('cut coverage');
 for(let j=0;j+1<cuts.length;j++){
 let R=(cuts[j]+cuts[j+1])/2; // r=R/240
 let I=[];for(let i=-83;i<=82;i++)if(4*Math.abs(i*60+T)<((i+1)%2?2*R:R))I.push(i);
 let u=[],w=[];for(let i of I){let [U,W]=uw(i,Math.abs(i*60+T),1,s);u.push(U);w.push(md(Math.sign(i*60+T)*W))}
 let key=[I,u,w].map(x=>x.join(",")).join(";");let actual=cache.get(key);
 if(actual===undefined){let H=I.map((i,k)=>I.map((j,l)=>i===j?w[k]:md((u[k]-u[l])*nz(j-i))));
 actual=I.length-rank(H);cache.set(key,actual)}
 let wo=Math.min(s===1?160:96,dist(R,1),dist(2*R,0)),we=Math.min(s===1?48:80,dist(R,0),dist(2*R,1));
 let predicted=(4*T<wo||4*(60-T)<we)?1:0;
 if(actual!==predicted)throw Error('leading rank '+JSON.stringify({s,R,T,I,actual,predicted}));
 panels++;let label=s+':'+actual;stats[label]=(stats[label]||0)+1;
 }}
if(panels!==1936||cache.size!==726||stats['1:0']!==667||stats['1:1']!==301||stats['2:0']!==726||stats['2:1']!==242)throw Error('counts');
let zero=0;
for(let s of [1,2])for(let R=5;R<164;R+=2){
 let I=[];for(let k=1;k<83;k++)if(4*k<(k%2?2*R:R))I.push(k);
 let u=[],w=[];for(let i of I){let [U,W]=uw(i,i*60,0,s);u.push(U);w.push(W)}
 let H=I.map((i,k)=>I.map((j,l)=>i===j?md(w[k]*nz(2*i)):md((u[k]-u[l])*nz(j*j-i*i))));
 if(rank(H)!==I.length)throw Error('zero square rank');zero++;
}
if(zero!==160)throw Error('zero coverage');
console.log('PASS',JSON.stringify({panels,stats,uniqueResiduePatterns:cache.size,zero,q}));
