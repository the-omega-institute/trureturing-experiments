const mod=(x,m)=>(x%m+m)%m;
const mm=(a,b)=>[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]];
const mv=(a,b)=>[a[0]*b[0]+a[1]*b[1],a[2]*b[0]+a[3]*b[1]];
const I=[1n,0n,0n,1n], C=[-1n,2n,0n,1n], B0=[0n,1n,1n,1n], v=[[0n,1n],[2n,1n]];
function ev(n){let e=0;while(n%2===0){e=1-e;n/=2}return e}
function ck(x,s){if(!x)throw Error(s)}
function eq(a,b){return a.every((x,i)=>x===b[i])}
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b){[a,b]=[b,a%b]}return a}
function eg(a,b){if(b===0n)return [a,1n,0n];let [g,x,y]=eg(b,a%b);return[g,y,x-a/b*y]}
function sameLine(a,b,m){a=a.map(x=>mod(x,m));b=b.map(x=>mod(x,m));let [g,u,w]=eg(b[0],b[1]),[gg,e,f]=eg(g,m);
 ck(gg===1n,'primitive target');let s=mod(e*(u*a[0]+w*a[1]),m);return gcd(s,m)===1n&&eq(a,b.map(x=>mod(s*x,m)))}
let panels=[],positions=0,profileChecks=0,startsChecked=0;
for(let j=0;j<=5;j++){
 let Q=4**j,P=8*Q,W=[I];for(let r=1;r<Q;r++)W.push(mm([BigInt(2*ev(r)),1n,1n,1n],W[r-1]));
 let U=W[Q-1],T=mm(B0,U),tau=T[0]+T[3],m=tau*tau+2n,R=mm(T,T);
 ck(U[1]===U[2]&&U[0]*U[3]-U[1]*U[2]===1n,'palindrome determinant');
 ck(eq(mm(R,R).map(x=>mod(x,m)),I.map(x=>mod(-x,m))),'R²');
 ck(sameLine(mv(R,v[0]),v[1],m)&&sameLine(mv(R,v[1]),v[0],m),'seed line swap');
 let starts=[I,T,mm(C,R),mm(T,mm(C,R)),mm(R,mm(C,R)),mm(T,mm(R,mm(C,R))),R.map(x=>-x),mm(T,R).map(x=>-x)];
 let st=I;for(let i=0;i<8;i++){ck(eq(st.map(x=>mod(x,m)),starts[i].map(x=>mod(x,m))),'actual block starts');st=mm(mm(ev(i+1)?C:I,T),st);startsChecked++}
 let profiles=[...v,...v.map(x=>mv(T,x))],occ=[0,0,0,0];
 for(let i=0;i<8;i++)for(let b=0;b<2;b++){
  let id=(i%2)*2+(i<4?b:1-b);ck(sameLine(mv(starts[i],v[b]),profiles[id],m),'seed profile');occ[id]++}
 ck(eq(occ,[4,4,4,4]),'multiplicity');
 let counts=[0,0,0,0];
 for(let r=0;r<Q;r++)for(let b=0;b<4;b++){let z=mv(W[r],profiles[b]);
  for(let c=0;c<2;c++){let should=(b===0&&r===0&&c===0)||(b===3&&r===Q-1&&c===1);
   ck((mod(z[c],m)===0n)===should,'exact profile zero');
   ck(should?z[c]=== (b===0?0n:m):z[c]>0n&&z[c]<m,'integer no wrap');
   counts[b]+=Number(should);profileChecks++}}
 ck(eq(counts,[1,0,0,1]),'profile zero counts');
 let zeros=0;for(let b=0;b<2;b++){let x=v[b][0],y=v[b][1];for(let r=0;r<P;r++){
  zeros+=Number(x===0n)+Number(y===0n);positions++;
  [x,y]=[mod(BigInt(2*ev(r+1))*x+y,m),mod(x+y,m)]}}
 ck(zeros===8,'literal two strip zero count');
 panels.push([j,Q,P,m.toString().length,zeros*2,4**(j+1)]);
}
console.log({panels,positions,profileChecks,startsChecked});
