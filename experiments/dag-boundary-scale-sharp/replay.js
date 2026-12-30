// Exact independent boundary scale/categorical cactus controls; no floating arithmetic.
const ck=(b,m)=>{if(!b)throw Error(m)};
const abs=x=>x<0?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a);
const det=(a,b)=>a[0]*b[1]-a[1]*b[0];
const C=b=>Math.max(1,(b-1)*(b-2));
const has=(a,b,s,cap)=>{for(let x=0;x<=Math.min(cap,Math.floor(s/a));x++)if((s-a*x)%b===0&&(s-a*x)/b<=cap)return true;return false};
let pairs=0,scales=0,holes=0,nondiv=0,edges=0,tables=0,signed=0;
function cactus(cols){
  let E=[],N=0,roots=[];
  for(const [a,b] of cols){
    let c=[-a-b,a,b],pos=[],neg=[];
    for(let j=0;j<3;j++){for(let k=0;k<Math.max(c[j],0)+1;k++)pos.push(j);for(let k=0;k<Math.max(-c[j],0)+1;k++)neg.push(j)}
    ck(pos.length===neg.length&&pos.length>=3,"cycle length");
    let m=pos.length,base=N;N+=2*m;roots.push(base);
    for(let j=0;j<m;j++){E.push([base+2*j,base+2*j+1,pos[j],roots.length-1,1]);E.push([base+2*j+1,base+2*((j+1)%m),neg[j],roots.length-1,-1])}
  }
  for(let j=1;j<roots.length;j++)E.push([roots[j-1],roots[j]+1,0,-1,0]);
  const margins=(x,M)=>{let v=Array(N).fill(0),z=[0,0,0];for(const [i,j,l,c,s] of E){let h=c<0?M:s===1?x[c]:M-x[c];v[i]+=h;v[j]+=h;z[l]+=h}return [v,z]};
  let [v,z]=margins(cols.map(()=>0),1);
  ck(z.every(n=>n>0),"positive default counts");
  return {E,N,margins,v,z};
}
for(let D=1;D<=30;D++)for(let t=1;t<=D;t++){
  let b=Math.floor(D/t),a=Math.max(1,b-1),cols=[[t*a,0],[t*b,0],[0,1],[1,1],[D,1]];
  let ds=cols.flatMap((u,i)=>cols.slice(i+1).map(v=>abs(det(u,v))));
  ck(Math.max(...ds)===D&&ds.reduce(gcd,0)===1,"ambient index and maximum");
  ck(gcd(t*a,t*b)===t,"face order");
  let c=cactus(cols);edges+=c.E.length;let [v,z]=c.margins([0,0,-1,1,0],1);
  ck(v.every((x,i)=>x===c.v[i])&&z[0]===c.z[0]-1&&z[1]===c.z[1]+1&&z[2]===c.z[2]&&z.every(x=>x>0),"literal signed target with positive owners");signed++;
  let [vr,zr]=c.margins([1,0,0,0,0],t*a);
  ck(vr.every((x,i)=>x===t*a*v[i])&&zr.every((x,i)=>x===t*a*z[i]),"literal nonnegative rational witness");
  for(let m=1;m<=t*(C(b)+b+2);m++){
    let got=false; if(m%t===0)got=has(a,b,m/t,m);
    let expected=false;for(let x=0;x<=Math.min(m,Math.floor(m/(t*a)));x++)if((m-t*a*x)%(t*b)===0&&(m-t*a*x)/(t*b)<=m)expected=true;
    ck(got===expected,"bounded original equation");
    if(m%t!==0||m/t>=C(b))ck(got===(m%t===0),"period/conductor");
    if(got){let x=0;while((m-t*a*x)%(t*b)!==0)x++;let y=(m-t*a*x)/(t*b);ck(x>=0&&y>=0&&x<=m&&y<=m,"cap");let [vv,zz]=c.margins([x,y,0,0,0],m);ck(vv.every((x,i)=>x===m*v[i])&&zz.every((x,i)=>x===m*z[i]),"actual categorical lift");tables++}
    scales++;
  }
  if(b>=3){ck(!has(a,b,C(b)-1,t*(C(b)-1)),"last hole");holes++}
  if(D%t)nondiv++;pairs++;
}
// Signed upper/lower fixed columns: independently use literal bounded enumeration and gcd.
let residuals=0,decisions=0,above=0,literal=0;
for(let a=-5;a<=5;a++)for(let b=-5;b<=5;b++){
 if(!a||!b)continue;
 for(let p=1;p<=3;p++)for(let q=1;q<=3;q++){
  const cols=[[a,0],[b,0],[1,1],[0,-1],[0,1]],U=[p,q,1,1,1];
  let ds=cols.flatMap((u,i)=>cols.slice(i+1).map(v=>abs(det(u,v))));
  let D=Math.max(...ds),g=gcd(a,b);
  ck(ds.reduce(gcd,0)===1&&g*(Math.max(abs(a),abs(b))/g)<=D,"det comparison");
  let L=Math.min(0,a*p)+Math.min(0,b*q),R=Math.max(0,a*p)+Math.max(0,b*q);
  // height max2: both positive height fixed upper; negative height fixed lower. a fixed=(1,2).
  for(let y=L+1;y<R;y++){
   let t=g/gcd(g,y),B=C(Math.floor(D/t)); residuals++;
   ck(t*(Math.max(abs(a),abs(b))/g)<=D,"t determinant");
   for(let m=1;m<=t*(B+2);m++){
    let got=false;for(let x=0;x<=m*p;x++){let k=m*y-a*x;if(k%b===0&&k/b>=0&&k/b<=m*q){got=true;break}}
    if(m<=5){let direct=false;for(let j=0;j<=m;j++)for(let k=0;k<=m;k++)for(let l=0;l<=m;l++){if(j-k+l!==2*m)continue;for(let x=0;x<=m*p;x++)for(let w=0;w<=m*q;w++)if(a*x+b*w+j===m*(y+1))direct=true}ck(got===direct,"literal upper/lower exposed reduction");literal++;}if(m%t!==0)ck(!got,"period");else if(m/t>=B){ck(got,"conductor");above++}
    decisions++;
   }
  }
 }
}
console.log({pairs,scales,holes,nondiv,edges,signed,tables,residuals,decisions,above,literal});
