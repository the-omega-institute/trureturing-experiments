const assert=(b,m)=>{if(!b)throw Error(m)};
let intervals=0,touch=0,boxes=0;
// endpoints in exact rational units; simulate two nondegenerate intervals touching
for(let lo=0;lo<=12;lo++)for(let hi=lo+1;hi<=12;hi++)for(let a=0;a<=12;a++)for(let b=a+1;b<=12;b++){
 intervals++;let x=Math.max(lo,a),y=Math.min(hi,b);
 if(x===y){touch++;assert((hi===a||b===lo)&&x!==0&&x!==12,"touch must oppose internal bounds")}
 if(lo===0&&a===0||hi===12&&b===12){boxes++;assert(x!==y,"common box endpoint singleton")}
}
// arbitrary odd subset switching: given unit angle values, test exact formula.
let switches=0,edges=0;
for(let n=3;n<=9;n++)for(let mask=1;mask<1<<n;mask++){
 const F=Array.from({length:n},(_,i)=>i).filter(i=>mask>>i&1);
 if(F.length%2===0)continue;const e=F[0],flip=F.slice(1);
 const angle=Array.from({length:n},(_,i)=>i===e? n-1:1);
 const orig=angle.map((x,i)=>flip.includes(i)?2*n-x:x);
 const lhs=orig.reduce((s,x,i)=>s+(F.includes(i)?x:-x),0);
 assert(lhs===(F.length-1)*2*n,"odd switching equality");
 assert(angle[e]===angle.reduce((s,x,i)=>s+(i===e?0:x),0),"single long equality");
 // Every even edge flip set comes from vertex signs on cycle.
 let sign=1;const vertex=[1];for(let i=0;i<n;i++){if(flip.includes(i))sign=-sign;if(i<n-1)vertex.push(sign)}
 assert(sign===1,"parity closure");for(let i=0;i<n;i++)assert((vertex[i]!==vertex[(i+1)%n])===flip.includes(i),"cut switch");
 switches++;edges+=n;
}
// Singular overlap Gram: overlap v1=(p,q,0,0), v2=k v1.
// Side1 vector c*v1+(0,0,r,0); side2 vector d*v1+(0,0,0,s).
// Their rational overlap projection coefficients (c,0),(d,0) give c*d*K11.
let glues=0;
for(let p=1n;p<=4n;p++)for(let q=0n;q<=3n;q++)for(let k=-3n;k<=3n;k++)for(let c=-2n;c<=2n;c++)for(let d=-2n;d<=2n;d++){
 let K=p*p+q*q;let u=[c*p,c*q,2n,0n],v=[d*p,d*q,0n,3n],dot=(x,y)=>x.reduce((s,a,i)=>s+a*y[i],0n);
 let a=[p,q,0n,0n],b=[k*p,k*q,0n,0n];
 assert(dot(a,b)===k*K&&dot(b,b)===k*k*K,"singular K");
 assert(dot(u,a)===c*K&&dot(u,b)===c*k*K&&dot(v,a)===d*K&&dot(v,b)===d*k*K,"rational projections");
 assert(dot(u,v)===c*d*K,"rational cross");glues++;
}
console.log("PASS interval pairs",intervals,"touches",touch,"box controls",boxes,"odd switches",switches,"cut edges",edges,"singular glues",glues);
