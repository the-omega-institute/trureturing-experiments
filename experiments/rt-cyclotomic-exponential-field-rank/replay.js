// Exact simple graph / signed flat caps / weighted rational block CPSD model.
const assert=(x,m)=>{if(!x)throw Error(m)};
let total=0,panels=[];
for(let s=1;s<=5;s++){
 const m=2**s,ord=2*m,mod=h=>((h%ord)+ord)%ord;
 let V=1,loops=[],base=[],edges=[],em=new Map(),tri=[];
 const fresh=()=>V++,ek=(i,j)=>i<j?i+","+j:j+","+i;
 function edge(i,j,h){assert(i!==j,"self edge");let k=ek(i,j);assert(!em.has(k),"parallel "+k);let e={i:Math.min(i,j),j:Math.max(i,j),h:mod(i<j?h:-h),n:edges.length};em.set(k,e);edges.push(e);return e;}
 const H=(i,j)=>{let e=em.get(ek(i,j));assert(e,"missing edge");return mod(i<j?e.h:-e.h)};
 function triangle(i,j,k,negative=null){assert(i!==j&&j!==k&&k!==i,"bad triangle");let T={v:[i,j,k],negative};assert(mod(H(i,j)+H(j,k)+H(k,i)+(negative?m:0))===0,"signed flat");tri.push(T)}
 for(let i=0;i<=s;i++){let a=fresh(),b=fresh();edge(0,a,0);edge(a,b,2**i);edge(b,0,0);base.push([a,b]);loops.push([0,a,b,0])}
 for(let i=0;i<s;i++){
  let [a,b]=base[i],[c,e]=base[i+1],p=[0,a,b,0,a,b,0,e,c],u=Array.from({length:9},fresh),cap=fresh();
  let U=p.map((x,t)=>H(x,p[(t+1)%9]));assert(mod(U.reduce((a,b)=>a+b,0))===0,"bottom word");
  let acc=0;for(let t=0;t<9;t++){let z=(t+1)%9;edge(p[t],u[t],0);edge(p[t],u[z],U[t]);edge(u[t],u[z],U[t]);edge(cap,u[t],acc);acc=mod(acc+U[t]);}assert(acc===0,"cap closure");
  for(let t=0;t<9;t++){let z=(t+1)%9;triangle(p[t],p[z],u[z]);triangle(p[t],u[t],u[z]);triangle(cap,u[t],u[z]);}
 }
 triangle(0,base[s][0],base[s][1],ek(...base[s]));
 assert(V===12*s+3&&edges.length===39*s+3&&tri.length===27*s+1,"counts");
 assert(new Set(tri.map(t=>t.v.slice().sort((a,b)=>a-b).join(","))).size===tri.length,"triangle duplicate");
 // Rational signed shift and positive W polynomial, denominator dW; trace shift exact.
 const dim=s===1?4:m;let dW,wp;
 if(s===1){dW=2n;wp=[[0,1n]]}else if(s%2===0){dW=BigInt(2**(s/2));wp=[[0,1n]]}else{dW=BigInt(6*2**((s-1)/2));wp=[[0,4n],[1,1n],[-1,1n]];}
 assert(wp[0][1]>wp.slice(1).reduce((n,x)=>n+(x[1]<0n?-x[1]:x[1]),0n),"strict W margin");
 const shiftTrace=h=>mod(h)===0?BigInt(dim):mod(h)===m?-BigInt(dim):0n;
 // Literal signed permutation action check independently
 function action(i,h){let z=i+mod(h),sg=1;while(z>=m){z-=m;sg=-sg}return [z,sg]}
 for(let h=0;h<ord;h++){let trace=0;for(let i=0;i<m;i++){let [j,sg]=action(i,h);if(j===i)trace+=sg;let [k,t]=action(j,-h);assert(k===i&&sg*t===1,"shift inverse");}assert(BigInt(trace*(dim/m))===shiftTrace(h),"shift trace");}
 const tw=h=>wp.reduce((z,[a,x])=>z+wp.reduce((y,[b,v])=>y+x*v*shiftTrace(h+a+b),0n),0n);
 assert(tw(0)===dW*dW,"Tr W² exactly1");
 let labels=[];
 function make(v,e){let ab=new Map(),bl=new Map();function b(i,j,h,c){h=mod(h);if(h>=m){h-=m;c=-c}bl.set(i+","+j,{i,j,h,c});}
  for(let [i,c] of v){ab.set(i,c);b(i,i,0,c)}
  for(let [ed,c] of e){ab.set(V+ed.n,c);b(ed.j,ed.i,ed.h,c);b(ed.i,ed.j,-ed.h,c)}
  labels.push({ab,bl});
 }
 for(let i=0;i<V;i++)make([[i,15]],[]);
 for(let ed of edges){let i=ed.i,j=ed.j;make([[i,3],[j,12]],[[ed,6]]);make([[i,12],[j,3]],[[ed,-6]]);make([[i,3],[j,12]],[[ed,-6]]);}
 for(let t of tri){let [i,j,k]=t.v;let es=[[i,j],[j,k],[k,i]].map(([a,b])=>[em.get(ek(a,b)),ek(a,b)===t.negative?-5:5]);make([[i,5],[j,5],[k,5]],es)}
 assert(labels.length===156*s+13,"label count");
 let id=0;
 for(let a of labels){let P=new Map(),acc=(i,j,h,c)=>{h=mod(h);if(h>=m){h-=m;c=-c}let k=i+","+j+","+h;P.set(k,(P.get(k)||0)+c)};
  for(let x of a.bl.values())for(let y of a.bl.values())if(x.j===y.i)acc(x.i,y.j,x.h+y.h,x.c*y.c);
  for(let x of a.bl.values())acc(x.i,x.j,x.h,-15*x.c);
  assert([...P.values()].every(x=>x===0),"literal projection square");id++;
 }
 let n=0;
 for(let i=0;i<labels.length;i++)for(let j=i;j<labels.length;j++){
  let A=labels[i],B=labels[j],g=0;for(let [k,x] of A.ab)g+=(k<V?1:2)*x*(B.ab.get(k)||0);
  let actual=0n;for(let x of A.bl.values()){let y=B.bl.get(x.j+","+x.i);if(y)actual+=BigInt(x.c*y.c)*tw(x.h+y.h)}
  assert(actual===BigInt(g)*dW*dW,"actual Gram");assert(g>=0&&g<=225,"integer bounds");if(i===j)assert(g===225,"norm1");n++;
 }
 total+=n;panels.push([s,V,edges.length,tri.length,labels.length,dim,id,n]);
}
console.log("PASS",total,JSON.stringify(panels));
