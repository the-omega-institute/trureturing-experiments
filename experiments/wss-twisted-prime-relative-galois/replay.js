// Finite arithmetic checks for the conditional twisted relative / absolute Galois theorem.
// No actual golden-prime search; group and graded arithmetic only.
const ok=(x,m)=>{if(!x)throw Error(m)},mod=(x,p)=>(x%p+p)%p;
function vp(x,p){let a=0;while(x&&x%p===0){a++;x/=p}return a}
function ord(x,p){let n=1,y=x%p;while(y!==1){y=y*x%p;n++}return n}
let shells=0,outer=0,radicals=0,initialBreaks=0,groups=0,elements=0,quotients=0,inertia=0,obstructions=0;
for(let p of [3,5,7,11]){
 let q=p-1,g=2;while(ord(g,p)!==q)g++;
 for(let a=1;a<=4;a++){
  let m=p**a,prod=1,delta=0,by=Array(a).fill(1);
  for(let u=2;u<m;u++)if(u%p){let j=vp(u-1,p);let x=mod(-(u-1)/p**j,p);by[j]=mod(by[j]*x,p);delta+=p**j;outer++}
  for(let j=0;j<a;j++){ok(by[j]===p-1,"outer shell sign");prod=mod(prod*by[j],p);shells++}
  ok(prod===mod((-1)**a,p),"outer sign");ok(delta===a*q*p**(a-1)-p**(a-1),"different");
  // arbitrary Fp uniformizer leading normalization cancels at every cyclotomic distance.
  for(let c=1;c<p;c++)for(let j=0;j<a;j++){let e=p**j%q,z=1;for(let k=0;k<e;k++)z=z*c%p;ok(z===c,"normalization")}
 }
 for(let s=2;s<=4;s++){
  let h=p**s,lam=q*h;
  for(let d=1;d<=p;d++){let z=d<q?d+1:d===p?2*p:0;
   for(let r=1;r<s;r++){let admissible=d!==q&&z-1>=p**r;ok(admissible===(d===p&&r===1),"break obstruction");obstructions++}
   if(d!==q){let psi=d<=q?d:q+p*(d-q);ok(psi===z-1,"Herbrand base change");initialBreaks++}
  }
  let z=2*p,delta=q*z,global=s*lam-h+delta;ok(global-s*lam+h===delta&&delta<=lam+q,"relative bound");
  for(let c=1;c<p;c++){let T=ord(c,p);if(c===1)ok(T===1,"cyclic residue");else ok(T>1,"noncyclic residue");radicals++}
  let csize=p**(s-1),mul=(a,b)=>[mod(a[0]+b[0],csize),mod(a[1]+b[1]*gpow[a[2]],p),mod(a[2]+b[2],q)],gpow=[1];for(let j=1;j<q;j++)gpow[j]=gpow[j-1]*g%p;
  let tau=[0,0,1],taui=[0,0,q-1],comm=new Set,old=[0,0,0];
  for(let y=0;y<p;y++){let x=[0,y,0],xi=[0,mod(-y,p),0],c=mul(mul(mul(tau,x),taui),xi);ok(c[0]===0&&c[2]===0,"commutator factor");comm.add(c[1])}
  ok(comm.size===p,"commutator full");groups++;
  for(let x=0;x<csize;x++)for(let y=0;y<p;y++)for(let t=0;t<q;t++){let a=[x,y,t],b=mul(tau,a),c=mul(a,tau);ok((b[1]===c[1])===(y===0),"tame-fixed");elements++}
  // Upper parameter u represented by k/q, including each jump and its right neighborhood.
  // F_s/Qp projection has order p^(max(s-ceil(u),0)); H survives until p/q.
  let last=0,lower=0;for(let k=1;k<=q*s+1;k++){
   let f=p**Math.max(0,s-Math.ceil(k/q)),e=k<=p?p:1,G=f*e;
   ok(G===p**(Math.max(0,s-Math.ceil(k/q))+(k<=p?1:0)),"upper groups");
   if(k<=p)lower+=q*p**s/G/q;
   if(k>1&&G!==last)ok((k-1)%q===0||k-1===p,"upper change");
   last=G;quotients++
  }
  ok(lower===2*p-1,"integrated relative H break");inertia++
 }
}
console.log("PASS",{shells,outer,radicals,initialBreaks,groups,elements,quotients,inertia,obstructions});