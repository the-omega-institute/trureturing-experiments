// Exact monomial controls for arbitrary-length ordered chain; all subtriples
// reduce analytically to at most three active coordinates.
const ck=(x,m)=>{if(!x)throw Error(m||"assert")};
const parity=x=>{let p=0;while(x){x&=x-1;p^=1}return p};
let reports=[];
for(let f of [[0,1],[0,1,3,2],[0,1,3,6,7,4,5,2]]){
 const n=f.length,s=Math.log2(n),dot=(x,y)=>parity(x&y);
 const B=(a,b)=>f[a]^f[b]^f[a^b],T=(a,b,c)=>dot(B(a,b),c);
 let signs=0,polar=0,cliff=0,local=0,gates=0;
 for(let a=0;a<n;a++)for(let b=0;b<n;b++){
  if(a!==b){ck(dot(f[a]^f[b],a^b)===1,"phase");signs++;}
  for(let c=0;c<n;c++){
   ck(B(a^b,c)===(B(a,c)^B(b,c)),"polar bilinear");
   ck(T(a,b,c)===T(a,c,b)&&T(a,b,c)===T(b,a,c),"polar symmetric");
   ck(T(a,a,c)===0&&T(a,b,b)===0,"polar alternating");polar++;
  }
 }
 function E(i,a,x){
  if(i<0)return [x,0];
  let q=(x>>(s*i))&(n-1),S=0;
  for(let k=0;k<i;k++)S^=(x>>(s*k))&(n-1);
  return [x^(a<<(s*i)),dot(f[a],q)^dot(S,f[q]^f[q^a])];
 }
 function adj(i,a,x){
  if(i<0)return [x,0];
  let y=x^(a<<(s*i));return [y,E(i,a,y)[1]];
 }
 function seq(L,x){let z=0;for(let[i,a,h]of L){let[y,v]=(h?adj:E)(i,a,x);x=y;z^=v;}return [x,z];}
 function neg(X,Y,x){
  let a=seq(X,x),b=seq(Y,x);ck(a[0]===b[0]&&(a[1]^b[1])===1,"opposite words");
 }
 function rel(i,j,a,ad){return ad?[[i,a,0],[j,a,1]]:[[j,a,0],[i,a,1]];}
 // rel(i,j,a,0) = E_i(a)^* E_j(a); ad=1 its adjoint.
 function biv(i,j,a,b){return [...rel(i,j,b,1),...rel(i,j,a,0)];}
 for(let i=-1;i<3;i++)for(let j=i+1;j<3;j++)for(let a=0;a<n;a++)for(let b=0;b<n;b++)if(a!==b)for(let x=0;x<n**3;x++){
  neg(biv(i,j,a,b),biv(i,j,b,a),x);cliff++;
 }
 // Direct matching bivector anticommutation of original nontrivial families.
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(let a=0;a<n;a++)for(let b=0;b<n;b++)if(a!==b)for(let x=0;x<n**3;x++){
  let A=biv(-1,i,a,b),B=biv(-1,j,a,b);neg([...A,...B],[...B,...A],x);local++;
 }
 // Every Q-style triple follows by gauging lowest setting i to Q:
 // after fixing inactive coordinates, representatives (-1,0,1) and (0,1,2).
 for(let [i,j,k]of [[-1,0,1],[0,1,2]])for(let d=1;d<n;d++)for(let y=1;y<n;y++)for(let x=0;x<n**3;x++){
  let sum=new Map();
  for(let t=0;t<n;t++){
   let X=biv(i,k,t^d,t),Y=biv(i,j,t,t^y);
   for(let L of [[...X,...Y],[...Y,...X]]){let[z,p]=seq(L,x);sum.set(z,(sum.get(z)||0)+(p?-1:1));}
  }
  ck([...sum.values()].every(v=>v===0),"actual Walsh triple gate");gates++;
 }
 reports.push({n,signs,polar,cliff,local,gates});
}
console.log("PASS exact active-coordinate monomial controls",JSON.stringify(reports));
