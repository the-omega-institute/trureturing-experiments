const assert=b=>{if(!b)throw Error('assert')};const U=[1n,0n,1n],D=[-1n,0n,1n],dirs=[U,D,[0n,1n,1n],[0n,-1n,1n],[3n,4n,5n],[3n,-4n,5n],[-3n,4n,5n],[-3n,-4n,5n]];
let panels=0,three=0,cutRejected=0,orderRejected=0,triangleRejected=0;
for(let den=2n;den<=25n;den++)for(let num=1n;num<den;num++){
 const C=(u,v)=>[den*u[2]*v[2]+(den-num)*(u[0]*v[0]+u[1]*v[1]),den*u[2]*v[2]];
 const cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0;
 const mul=(a,b)=>[a[0]*b[0],a[1]*b[1]];
 const t=[num,den],one=[1n,1n];
 assert(cmp(mul(t,C(U,U)),mul(t,t))>0);three++;
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let x of dirs)for(let y of dirs){
  let w=[],z=[x,y];for(let a=0;a<4;a++)w.push(a===i||a===j?U:z.shift());
  panels++;let g=w.map(a=>w.map(b=>C(a,b)));
  if([0,1,2].some(a=>cmp(g[a][a+1],one)>0)){cutRejected++;continue;}
  if([0,1,2].some(a=>[a+1,a+2].filter(b=>b<3).some(b=>[b+1,b+2].filter(c=>c<4).some(c=>cmp(g[a][c],g[a][b])<0||cmp(g[a][c],g[b][c])<0)))){orderRejected++;continue;}
  let bad=false;for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)for(let c=b+1;c<4;c++)if(cmp(mul(t,g[a][c]),mul(g[a][b],g[b][c]))!==0)bad=true;
  assert(bad);triangleRejected++;
 }
}
assert(panels===cutRejected+orderRejected+triangleRejected);console.log(JSON.stringify({panels,three,cutRejected,orderRejected,triangleRejected}));
