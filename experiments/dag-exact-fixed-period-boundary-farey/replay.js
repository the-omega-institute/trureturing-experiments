// Exact integer replay. All integers and products remain far below 2^53.
const ok=(x,m)=>{if(!x)throw Error(m)};
const gcd=(a,b)=>b?gcd(b,a%b):a, det=(u,v)=>u[0]*v[1]-u[1]*v[0];
function det3(a,b,c){return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])}
function chooseCoin(s,q,e){if(s<0)return null;for(let x=0;q*x<=s;x++)if((s-q*x)%e===0)return [x,(s-q*x)/e];return null}
let pairs=0,decisions=0,edgeChecks=0,rawMinors=0,rawKernelChecks=0,rawTables=0,nondividing=0,failures=0;
for(let D=1;D<=22;D++)for(let d=1;d<=D;d++){
 let b=Math.floor(D/d),F=[];for(let q=1;q<=b;q++)for(let a=0;a<=q;a++)if(gcd(a,q)===1)F.push([a,q]);
 F.sort((x,y)=>x[0]*y[1]-y[0]*x[1]);
 for(let j=1;j<F.length;j++){
  let [a,q]=F[j-1],[c,e]=F[j];ok(c*q-a*e===1,"Farey determinant");pairs++;if(D%d)nondividing++;
  let cols=[[d*q,0],[d*e,0],[0,1],[1,1],[D,1]],mx=0;
  for(let i=0;i<5;i++)for(let k=i+1;k<5;k++)mx=Math.max(mx,Math.abs(det(cols[i],cols[k])));
  ok(mx===D&&Math.abs(det(cols[2],cols[3]))===1,"full determinant/surj");
  let edges=[],L=0,R=0,left0=[],right0=[];
  for(let i=0;i<5;i++){
   let [v,w]=cols[i],signed=[-v-w,v,w],P=[],N=[];
   for(let h=0;h<3;h++){for(let k=0;k<Math.max(0,signed[h]);k++)P.push(h);for(let k=0;k<Math.max(0,-signed[h]);k++)N.push(h);P.push(h);N.push(h)}
   ok(P.length===N.length&&P.length>=3,"lists");
   left0.push(L);right0.push(R);
   for(let k=0;k<P.length;k++){edges.push([L+k,R+k,P[k],i,1]);edges.push([L+(k+1)%P.length,R+k,N[k],i,-1])}
   L+=P.length;R+=P.length;
  }
  for(let i=1;i<5;i++)edges.push([left0[i-1],right0[i],0,-1,0]);edgeChecks+=edges.length;
  function raw(m,z,change=false){let l=Array(L).fill(0),r=Array(R).fill(0),third=[0,0,0];for(let [a,c,h,i,t] of edges){let v=i<0?(change?0:m):(t===1?z[i]:(change?0:m)-z[i]);l[a]+=v;r[c]+=v;third[h]+=v}return[l,r,third]}
  let base=raw(1,[0,0,0,0,0]),target=[base[0],base[1],[base[2][0]-1,base[2][1]+1,base[2][2]]];
  ok(target.flat().every(x=>x>0),"positive owner totals");
  const check=(m,z)=>{let x=raw(m,z);for(let i=0;i<3;i++)for(let k=0;k<x[i].length;k++)ok(x[i][k]===m*target[i][k],"literal margin");rawTables++};
  check(1,[0,0,-1,1,0]);let den=2*d*q*e;check(den,[e,q,0,0,0]);ok(e<den&&q<den,"strict free witness");
  let K=[[1,0,0],[0,1,0],[d*q,d*e,D-1],[-d*q,-d*e,-D],[0,0,1]];
  for(let k=0;k<3;k++){let z=K.map(r=>r[k]),chg=raw(0,z,true);ok(chg.flat().every(x=>x===0),"actual raw kernel");rawKernelChecks++}
  let rawRows=edges.map(([a,c,h,i,t])=>i<0?[0,0,0]:K[i].map(v=>v*t));let uniq=[...new Map(rawRows.map(r=>[r.join(),r])).values()];let maxK=0;
  for(let i=0;i<uniq.length;i++)for(let k=i+1;k<uniq.length;k++)for(let l=k+1;l<uniq.length;l++){rawMinors++;maxK=Math.max(maxK,Math.abs(det3(uniq[i],uniq[k],uniq[l])))}
  ok(maxK===D,"raw max kernel minor");
  let scales=new Set();for(let m=1;m<=d*(2*b+2)+1;m++)scales.add(m);for(let s of [Math.max(1,(b-1)*(b-2)-1),Math.max(1,(b-1)*(b-2)),b*b+1]){scales.add(d*s);scales.add(d*s+1)}
  for(let m of scales){decisions++;let z=m%d===0?chooseCoin(m/d,q,e):null,grid=m%d===0&&(BigInt(m/d)*BigInt(a)+BigInt(q)-1n)/BigInt(q)<=BigInt(m/d)*BigInt(c)/BigInt(e);
   ok(!!z===grid,"exact fixed-period Farey vs coin");if(z){ok(z[0]<=m&&z[1]<=m,"cap auto");check(m,[...z,0,0,0])}else failures++;
  }
 }
}
console.log("PASS",{pairs,decisions,nondividing,failures,edgeChecks,rawMinors,rawKernelChecks,rawTables});
