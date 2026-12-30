// Exact price-order coverage for 3 antipodal axes with a fixed positive triangle.
const perms=[];function gen(a){if(a.length===6){perms.push(a);return}for(let i=0;i<6;i++)if(!a.includes(i))gen([...a,i])}gen([]);
const axes=[[0,1],[0,2],[1,2]],result=[];
for(let pos=-1;pos<3;pos++){
 const dot=(i,j)=>{let a=i>>1,b=j>>1;if(a===b)return -1;let p=axes.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));return (p===pos?1:-1)*(i%2===j%2?1:-1)};
 const req=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if(dot(i,j)>0)req.push([i,j]);
 let survivors=0;for(const order of perms){let rank=new Map(order.map((x,i)=>[x,i])),C=[];
 for(let a=0;a<3;a++)for(let s=0;s<2;s++){let S=[2*a,2*a+1,...[0,1,2].filter(b=>b!==a).map(b=>2*b+s)].sort((i,j)=>rank.get(i)-rank.get(j));
 if(S.slice(0,-1).some((i,k)=>dot(i,S[k+1])>0))continue;
 let lo=Math.min(rank.get(2*a),rank.get(2*a+1)),hi=Math.max(rank.get(2*a),rank.get(2*a+1));if(S.some(i=>(i>>1)!==a&&rank.get(i)>lo&&rank.get(i)<hi))continue;
 C.push({a,s,S})}
 for(let s=0;s<2;s++){let S=[s,2+s,4+s].sort((i,j)=>rank.get(i)-rank.get(j));if(S.slice(0,-1).every((i,k)=>dot(i,S[k+1])<=0))C.push({a:-1,s,S})}
 const cover=(c,p)=>c.S.includes(p[0])&&c.S.includes(p[1]);
 if(!req.every(p=>C.some(c=>cover(c,p))))continue;
 survivors++;if(pos===-1)throw Error("all negative survivor");
 let [A,B]=axes[pos],T=[0,1,2].find(i=>i!==A&&i!==B);
 let forced=C.filter(c=>req.some(p=>cover(c,p)&&C.filter(k=>cover(k,p)).length===1));
 for(let a of [A,B])for(let s=0;s<2;s++)if(!forced.some(c=>c.a===a&&c.s===s))throw Error("missing unique aug");
 const F=forced.filter(c=>c.a===A||c.a===B);
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if(!(i===2*T&&j===2*T+1)&&!F.some(c=>cover(c,[i,j])))throw Error("missing edge");
 }
 result.push(survivors);
}
if(perms.length!==720||result.join()!=="0,8,8,8")throw Error("counts");
console.log("PASS",perms.length,result);
