const assert=x=>{if(!x)throw Error("assert")};
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const T=Array.from({length:128},(_,x)=>x).filter(x=>pop(x)===3);
assert(T.length===35);
const E=T.map(x=>Array.from({length:7},(_,i)=>(x>>i)&1));
for(let i=0;i<7;i++)for(let j=0;j<7;j++)assert(E.reduce((a,e)=>a+e[i]*e[j],0)===(i===j?15:5));
let adj=0,dis=0,star=0,full=0;
for(let x of T)for(let y of T)if(x!==y){
 const n=pop(x&y);
 if(n===0){dis++;assert(pop(x|y)===6);}
 if(n===2){adj++;const z=127^(x|y);assert(pop(z)===3&&!(z&x)&&!(z&y));
 const P=x&y,A=x^P,B=y^P,U=x|y;
 for(let z of T)if(z!==x&&z!==y&&pop(z&x)===2&&pop(z&y)===2){
 if((z&P)===P){star++;}else{full++;assert((z&A)!==0&&(z&B)!==0&&(z&U)===z);
 for(let w of T)if(w!==x&&w!==y&&w!==z&&pop(w&x)===2&&pop(w&y)===2&&pop(w&z)===2)assert((w&U)===w);
 }}}
 if(n===1){const U=(x|y)^(x&y),F=T.filter(z=>(z&(x&y))&&(z&U)=== (z^(x&y)));assert(F.length===6);
 for(let z of F)assert(F.includes((x&y)|(U^(z&U))));}
}
for(let u=0;u<7;u++){const F=T.filter(x=>!((x>>u)&1));assert(F.length===20);for(let v=0;v<7;v++)assert(F.filter(x=>(x>>v)&1).length===(v===u?0:10));}
const seen=new Set([T[0]]);for(let t of seen)for(let y of T)if(pop(t&y)===2)seen.add(y);assert(seen.size===35);
console.log("PASS",adj,dis,star,full,"ordered Johnson and clique controls");
