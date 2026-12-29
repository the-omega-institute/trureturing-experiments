"use strict";
const assert=(p,m)=>{if(!p)throw Error(m)};
let seed=130712,rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n);
let metrics=0;
for(let i=0;i<40000;i++){
 const [r,a,b,c,d]=Array.from({length:5},()=>2n+BigInt(rand(2000)));
 const den=r*r-1n,X=a*a+d*d+2n*r*a*d,Y=b*b+c*c+2n*r*b*c+den;
 const N0=a*b+c*d+r*(a*c+b*d),n=1n+BigInt(rand(100)),l=n+BigInt(rand(100)),m=l+1n+BigInt(rand(100));
 // Direct scaled D1/λ², numerator over l² or m².
 const qL=(l*a)**2n+(l*d)**2n+2n*r*l*a*l*d+den*n*n;
 const qM=(m*a)**2n+(m*d)**2n+2n*r*m*a*m*d+den*n*n;
 assert(qL===l*l*X+den*n*n&&qM===m*m*X+den*n*n,"normalization");
 assert(qL*Y*m*m>qM*Y*l*l,"strict normalized square root");
 const scaledN=l*a*b+c*l*d+r*(l*a*c+b*l*d);
 assert(scaledN===l*N0&&den>0n&&X>0n&&Y>0n,"actual numerator scale");metrics++;
}
function closure(rows,n,pick){
 let bits=Array(n+1).fill(0);bits[0]=3;
 for(;;){let E=[];
 for(let row of rows)for(let j=0;j<6;j++){
 let e=row.owner[j],need=row.mark[j]?2:1;
 if(!(bits[e]&need)&&row.owner.every((f,k)=>k===j||!!(bits[f]&(row.mark[k]?1:2))))E.push([e,need]);
 }
 if(!E.length)return bits;let [e,b]=pick(E);bits[e]|=b;
 }
}
function add(rows,e,f,se,sf){
 let mark=[1,0,0,1,0,0],a=Array(6).fill(0);a[se?0:1]=e;
 if(f)a[sf?3:2]=f;rows.push({owner:a,mark})
}
function verify(rows,n){
 let a=closure(rows,n,E=>E[0]),b=closure(rows,n,E=>E.at(-1)),R=new Set(a.map((v,i)=>v===1?i:-1).filter(i=>i>0));
 assert(JSON.stringify(a)===JSON.stringify(b)&&a.every(v=>v&1),"all lower");
 for(let e of R){let selected=rows.filter(row=>row.owner.some((f,j)=>f===e&&row.mark[j]));
 assert(selected.length===2,"two selected demands");
 for(let row of selected){
 let j=row.owner.indexOf(e),o=(j+3)%6;
 assert(!R.has(row.owner[o]),"opposite pinned");
 let rest=row.owner.map((f,k)=>k!==j&&R.has(f)?k:-1).filter(k=>k!==-1);
 assert(rest.length===1&&!row.mark[rest[0]],"one unknown transverse");
 }
 }
 return R.size;
}
let graph=0,stalled=0,cyc=0;
for(let test=0;test<5000;test++){
 const n=3+rand(24),sel=Array(n+1).fill(0),tr=Array(n+1).fill(0),rows=[];
 function A(e,f,se,sf){add(rows,e,f,se,sf);(se?sel:tr)[e]++;if(f)(sf?sel:tr)[f]++}
 for(let e=1;e<=n;e++){let f=e%n+1;if(rand(4))for(let k=0,T=1+rand(2);k<T;k++)A(e,f,sel[e]<2&&rand(2),sel[f]<2&&rand(2))}
 for(let e=1;e<=n;e++){while(sel[e]<2)A(e,0,1,0);while(tr[e]<4)A(e,0,0,0)}
 stalled+=verify(rows,n);graph++;
}
for(let n=3;n<=30;n++)for(let orient of [0,1,2]){
 let rows=[];for(let e=1;e<=n;e++){let f=e%n+1;
 for(let k=0;k<2;k++)add(rows,e,f,k<orient,k>=orient);
 for(let k=0;k<2;k++)add(rows,e,0,0,0);
 }
 assert(verify(rows,n)===n,"complete cycle residual");cyc++;
}

let triangles=0,triangleResidual=0;
function triple(mask){let selected=[],zero=[];for(let e=1;e<=3;e++)((mask>>(e-1))&1?selected:zero).push(e);
 let row=Array(6).fill(0);selected.forEach((e,i)=>row[[0,3][i]]=e);zero.forEach((e,i)=>row[[1,2,4,5][i]]=e);return {owner:row,mark:[1,0,0,1,0,0]}}
function fillTriangle(rows){
 let s=[0,0,0,0],t=[0,0,0,0];for(let row of rows)for(let k=0;k<6;k++)if(row.owner[k]){(row.mark[k]?s:t)[row.owner[k]]++}
 if(s.some(v=>v>2))return;
 for(let e=1;e<=3;e++){while(s[e]++<2)add(rows,e,0,1,0);while(t[e]++<4)add(rows,e,0,0,0)}
 let res=verify(rows,3);assert(res<=2,"triangle one upper learned");triangleResidual+=res;triangles++;
}
for(let a=0;a<7;a++){
 for(let b=0;b<7;b++)fillTriangle([triple(a),triple(b)]);
 for(let code=0;code<125;code++){
 let rows=[triple(a)],z=code;
 for(let [e,f] of [[1,2],[2,3],[1,3]]){let t=z%5;z=Math.floor(z/5);if(t)add(rows,e,f,(t-1)&1,((t-1)>>1)&1)}
 fillTriangle(rows);
 }
}
console.log(JSON.stringify({status:"PASS",metrics,graph,stalled,cyc,triangles,triangleResidual}));
