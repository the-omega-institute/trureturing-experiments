// Independent audit: exact integer rooted parity/chord likelihood and Fourier rank formula.
function pc(x){let n=0;while(x){x&=x-1;n++}return n}
function rk(xs){const basis=[];for(let x of xs){while(x){let i=31-Math.clz32(x);if(basis[i])x^=basis[i];else{basis[i]=x;break}}}return basis.filter(Boolean).length}
let checks=0,panels=0,cases=0,treeCases=0,nontrivial=0,singleton=0,rawCases=0,rawPanels=0,rawChecks=0;let seed=19022;function rand(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n}
for(let b=1;b<=4;b++)for(let m=0;m<=3;m++)for(let c=0;c<350;c++){
 const mask=(1<<b)-1;let h=Array.from({length:m},(_,j)=>mask<<(j*b));let p=Array.from({length:b},()=>rand(1<<m));let chi=0;for(let i=0;i<b;i++)for(let j=0;j<m;j++)if(p[i]>>j&1)chi|=1<<(j*b+i)
 const tree=c<175, k=tree?m:rand(5),Q=Array.from({length:k},(_,j)=>tree?1<<j:rand(1<<m)),F=Array.from({length:k},()=>c%4===0?1<<rand(b):rand(1<<b));let rows=Q.map((q,l)=>Array.from({length:b},(_,i)=>F[l]>>i&1?Array.from({length:m},(_,j)=>q>>j&1?1<<(j*b+i):0).reduce((a,u)=>a|u,0):0).filter(x=>x!==0))
 let E=Array.from({length:1<<(b*m)},(_,x)=>x).filter(x=>h.every(row=>pc(row&x)%2===0)),H=1<<k,M=Array(H).fill(0),D=Array(H).fill(0),raw=Array.from({length:2},()=>Array.from({length:1<<b},()=>Array(H).fill(0)));
 for(let x of E){let z=0;for(let l=0;l<k;l++)if(rows[l].every(r=>pc(x&r)%2===0))z|=1<<l;M[z]++;D[z]+=pc(x&chi)%2?-1:1;panels++
 if(c<40){let shift=0;for(let i=0;i<b;i++){let pathMask=0;for(let j=0;j<m;j++)if(p[i]>>j&1)pathMask|=1<<(j*b+i);if(pc(pathMask&x)%2)shift|=1<<i}for(let root=0;root<=mask;root++){raw[pc(root)%2][root^shift][z]++;rawPanels++}}}
 let mass=[],signed=[];for(let s=0;s<H;s++){let r=h.concat(rows.flatMap((R,l)=>(s>>l&1)?R:[]));let rank=rk(r);mass[s]=2**(b*m-rank);signed[s]=rk(r.concat([chi]))===rank?mass[s]:0}
 let tv=0;for(let z=0;z<H;z++){let t=(H-1)^z,N=0,V=0;for(let u=t;;u=(u-1)&t){let sgn=pc(u)%2?-1:1;N+=sgn*mass[z|u];V+=sgn*signed[z|u];if(!u)break}if(N!==M[z]||V!==D[z])throw Error('IE '+b+' '+m+' '+z);tv+=Math.abs(V);checks+=2;if(c<40){for(let e=0;e<2;e++)for(let a=0;a<=mask;a++){if(2*raw[e][a][z]!==N+((e+pc(a))%2?-1:1)*V)throw Error('raw');rawChecks++}}}
 if((tv>0)!==(signed[H-1]>0))throw Error("rank criterion");checks++;if(tv>0&&tv<E.length)nontrivial++;if(F.every(f=>pc(f)<=1)){if(tv!==0&&tv!==E.length)throw Error('binary');singleton++;checks++}
 if(tree){let x=E.length;for(let j=0;j<m;j++){let a=0;for(let i=0;i<b;i++)if(p[i]>>j&1)a|=1<<i;let f=F[j];if(a===0||a===mask)continue;let inform=((a&~f)===0)||(((mask^a)&~f)===0);x*=inform?2*2**(-Math.min(pc(f),b-1)):0}if(x!==tv)throw Error("tree");treeCases++;checks++}if(c<40)rawCases++;cases++;
}
console.log(JSON.stringify({cases,treeCases,panels,checks,nontrivial,singleton,rawCases,rawPanels,rawChecks}));
