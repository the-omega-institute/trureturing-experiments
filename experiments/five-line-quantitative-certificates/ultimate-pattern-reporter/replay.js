"use strict";
const words=d=>Array.from({length:2**d},(_,i)=>i.toString(2).padStart(d,"0")).map(w=>d?w:"");
const range=n=>Array.from({length:n},(_,i)=>i);
const unique=a=>new Set(a).size;
function check(patterns,N,q,A,single=false){
 const D=Math.max(...patterns.map(w=>w.length)),H=Math.max(N,D-1), times=H+q;
 const norm=t=>t<H?t:H+(t-H)%q;
 const out=(t,w)=>patterns.reduce((bits,p,i)=>bits|(w.endsWith(p)?A(i,t):0),0);
 const states=[], idx=new Map(), add=(t,h)=>{let k=t+"|"+h;if(!idx.has(k)){idx.set(k,states.length);states.push([t,h]);}return idx.get(k);};
 add(0,"");const trans=[];
 for(let i=0;i<states.length;i++){
   let [t,h]=states[i];trans[i]=["0","1"].map(b=>[out(t+1,h+b),add(norm(t+1),(h+b).slice(Math.max(0,h.length+1-(D-1))))]);
 }
 let cl=states.map(()=>0), rounds=0;
 for(;;){const ids=new Map();let next=trans.map(row=>{const key=row.map(([v,j])=>v+":"+cl[j]).join("|");if(!ids.has(key))ids.set(key,ids.size);return ids.get(key);});rounds++;if(unique(next)===unique(cl)){cl=next;break;}cl=next;}
 const longs=t=>range(H+q).map(j=>words(D).map(w=>out(t+D+j,w)).join(",")).join(";");
 const short=(t,h)=>range(D-1).map(j=>words(j+1).map(v=>out(t+j+1,h+v)).join(",")).join(";");
 const sig=states.map(([t,h])=>longs(t)+"|"+short(t,h));
 if(unique(cl)!==unique(sig))throw Error("signature mismatch");
 const left=new Map(),right=new Map();
 sig.forEach((s,i)=>{const g=cl[i];if((left.has(s)&&left.get(s)!==g)||(right.has(g)&&right.get(g)!==s))throw Error("partition mismatch");left.set(s,g);right.set(g,s);});
 if(single){
   const w=patterns[0],d=D,groups=new Map();
   for(let t=0;t<times;t++){
     const tail=range(H+q).map(j=>A(0,t+d+j)).join(",");
     if(!groups.has(tail))groups.set(tail,new Set(["blank"]));
     const count=groups.get(tail);
     for(let r=1;r<d&&r<=t;r++){
       if(!A(0,t+d-r))continue;
       const vec=range(d-1).map(j=>{let k=j+1;return w.slice(0,r).endsWith(w.slice(0,d-k))?A(0,t+k):0;});
       count.add(vec.join(","));
     }
   }
   const c=[...groups.values()].reduce((a,s)=>a+s.size,0);
   if(c!==unique(cl))throw Error("refinement mismatch "+JSON.stringify({w,N,q,c,actual:unique(cl)}));
 }
 return {n:unique(cl),raw:states.length,rounds};
}
let runs=0,raw=0,rounds=0,bounds=0,sharp=0,multi=0,periodic=0;
function accum(a){runs++;raw+=a.raw;rounds+=a.rounds;}
for(let d=1;d<=4;d++)for(let w of words(d))for(let L=0;L<=7;L++)for(let seq of words(L)){
 const A=(i,t)=>t>0&&t<=L?Number(seq[t-1]):0;
 const a=check([w],L,1,A,true);accum(a);
 const vis=range(L).map(j=>j+1).filter(t=>t>=d&&A(0,t));
 if(!vis.length){if(a.n!==1)throw Error("invisible");continue;}
 const last=vis.at(-1),m=vis.length,lo=last+1,hi=lo+(d-1)*(m-1);
 if(a.n<lo||a.n>hi)throw Error("bound");
 bounds++;
 if(m===1||vis.at(-2)<=last-d+1){if(a.n!==hi)throw Error("sharp");sharp++;}
}
let seed=289325;const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return Math.floor(seed/2**32*n);};
for(let k=0;k<1600;k++){
 let d=1+rand(4),w=words(d)[rand(2**d)],N=rand(6),q=1+rand(4),s=range(N+q).map(()=>rand(8));
 const A=(i,t)=>t<=0?0:s[t-1<N?t-1:N+(t-1-N)%q];
 accum(check([w],N,q,A,true));periodic++;
}
for(let k=0;k<1500;k++){
 let n=2+rand(4),p=range(n).map(()=>{let d=1+rand(4);return words(d)[rand(2**d)];});
 let N=rand(6),q=1+rand(4),s=p.map(()=>range(N+q).map(()=>rand(8)));
 const A=(i,t)=>t<=0?0:s[i][t-1<N?t-1:N+(t-1-N)%q];
 accum(check(p,N,q,A));multi++;
}
console.log(JSON.stringify({runs,raw,rounds,bounds,sharp,multi,periodic}));
let distinct=0;
for(let d=1;d<=4;d++)for(let w of words(d))for(let L=0;L<=6;L++)for(let seq of words(L)){
 const A=(i,t)=>t>0&&t<=L&&Number(seq[t-1])?2**(t-1):0;
 let vis=range(L).map(j=>j+1).filter(t=>t>=d&&A(0,t));if(!vis.length)continue;
 let r=check([w],L,1,A,true);
 if(r.n!==vis.at(-1)+1+(d-1)*(vis.length-1))throw Error("distinct");
 distinct++;
}
for(let w of ["000","010"])console.log(w,check([w],4,1,(i,t)=>t===3||t===4?1:0,true));
console.log("distinct",distinct);