// Exact crossing table and all-lifetime deficit for any supplied polygon loop.
const assert=(b,m)=>{if(!b)throw Error(m)},pair=(i,j)=>i<j?[i,j]:[j,i];
function crosses(e,f){let [a,b]=e,[c,d]=f;return a<c&&c<b&&b<d||c<a&&a<d&&d<b}
let table=new Map(),checks=0;
for(let n=4;n<=12;n++)for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++){
 const Q=[a,b,c,d],diag=[[a,c],[b,d]],side=[[a,b],[b,c],[c,d],[a,d]];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let D=[i,j],h=+Q.includes(i)+ +Q.includes(j),q=diag.filter(e=>crosses(e,D)).length,s=side.filter(e=>crosses(e,D)).length;
 let possible=h===0?[[0,0],[1,2],[2,2]]:h===1?[[0,0],[1,1]]:[[0,0],[1,0]];
 assert(possible.some(([u,v])=>u===q&&v===s),'crossing table');
 assert(s<=2*q,'side bound');checks++;let k=h+':'+q+':'+s;table.set(k,(table.get(k)||0)+1);
 }}
// Exact actual valid degree-four octagon loop, weighted crossing deficit for each initial diagonal.
const n=8,P=e=>[Math.floor(e/n),e%n],K=(a,b)=>Math.min(a,b)*n+Math.max(a,b);
const init=[15,23,31,38,39],path=[[15,2],[23,3],[39,30],[31,6],[38,29],[30,5],[3,21],[2,13],[5,14],[6,15],[29,20],[21,12],[13,38],[14,39],[12,23],[20,31]];
let now=new Map(init.map(e=>[e,{birth:0,degree:0}])),life=[];
for(let t=0;t<path.length;t++){let [old,ne]=path[t];assert(now.has(old)&&!now.has(ne)&&crosses(P(old),P(ne)),'flip');
 let sides=P(old).flatMap(i=>P(ne).map(j=>K(i,j)));
 const sideEdges=sides.filter(e=>{let[a,b]=P(e);return b-a!==1&&b-a!==n-1});
 assert(sideEdges.every(e=>now.has(e)),'actual current quad sides');
 let x=now.get(old);life.push({edge:old,birth:x.birth,death:t+1,degree:x.degree+1});now.delete(old);
 for(const e of sideEdges)now.get(e).degree++;
 now.set(ne,{birth:t+1,degree:1});
}
assert([...now.keys()].sort((a,b)=>a-b).join()===init.join(),'return');
let rows=[];
for(let e of init){
 let C=life.filter(a=>a.birth>0&&crosses(P(a.edge),P(e))),sum=C.reduce((z,a)=>z+a.degree,0),M1=0,M2=0,E1=0,E2=0;
 for(const [old,ne] of path){let q=+crosses(P(old),P(e))+ +crosses(P(ne),P(e)),quad=[...P(old),...P(ne)],h=P(e).filter(v=>quad.includes(v)).length;
 if(q===2)M2++;else if(q===1&&h===0)M1++;else if(q===1&&h===1)E1++;else if(q===1&&h===2)E2++;
 }
 assert(M1+2*M2+E1+E2===2*C.length,'selected count');
 assert(sum===6*C.length-2*M2-E1-2*E2&&E2>=2&&C.length>0,'degree deficit');
 rows.push({d:P(e),C:C.length,sum,M1,M2,E1,E2,deficit:6*C.length-sum});
}
console.log(JSON.stringify({status:'PASS',checks,table:[...table],rows}));
