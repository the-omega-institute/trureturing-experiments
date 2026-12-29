const ok=(x,m)=>{if(!x)throw Error(m)},mod=(x,p)=>((x%p)+p)%p,eq=(a,b)=>a.every((v,i)=>v===b[i]);
let tables=0,jacobi=0,valid=0,carry=0,counts=0;
for(let p of [7,11,13]){
 const zero=()=>Array(7).fill(0),e=i=>zero().map((_,j)=>Number(i===j)),add=(x,y)=>x.map((v,i)=>mod(v+y[i],p)),basis=Array.from({length:7},(_,i)=>e(i));
 for(let path of ["X","Y","XY","YX"])for(let Q of [0,1]){let P=1-Q;
  for(let H of path==="XY"?Array.from({length:p},(_,i)=>i):path==="X"&&Q?Array.from({length:p},(_,i)=>i):[0])
  for(let K of path==="X"&&Q||path==="XY"&&P||path==="YX"&&Q?Array.from({length:p},(_,i)=>i):[0]){
   tables++;
   function br(a,b){let z=zero(),f=(i,j)=>mod(a[i]*b[j]-a[j]*b[i],p);
    // x,y,c,u/v,z,w,t
    z[2]=f(0,1);z[6]=P*f(0,5)+Q*f(1,5);
    if(path==="X"){z[3]=f(0,2);z[4]=f(0,3);z[5]=f(0,4);z[6]+=H*f(1,2)+K*f(1,4)-K*f(2,3)-Q*f(2,4)}
    else if(path==="Y"){z[3]=f(1,2);z[4]=f(1,3);z[5]=f(1,4);z[6]+=P*f(2,4)}
    else if(path==="XY"){z[3]=f(0,2);z[4]=f(0,3);z[5]=H*f(1,2)+f(1,4)-f(2,3);z[6]+=K*f(1,2)+H*P*f(1,3)+P*f(2,4)}
    else {z[3]=f(1,2);z[4]=f(1,3);z[5]=f(0,4)+f(2,3);z[6]+=K*f(1,4)-Q*f(2,4)}
    return z.map(v=>mod(v,p))
   }
   let good=true;for(let x of basis)for(let y of basis)for(let z of basis){if(!eq(add(add(br(x,br(y,z)),br(y,br(z,x))),br(z,br(x,y))),zero()))good=false;jacobi++}
   ok(good===(path==="X"&&P===1||path==="Y"&&Q===1),"terminal Jacobi");if(good)valid++;
  }
 }
 let pp=BigInt(p);
 for(let a of [2,3,4,5,6]){
  const m=pp**BigInt(a-1);let co=[0n],v=1n;for(let j=1;j<=5;j++){v=v*(m-BigInt(j)+1n)/BigInt(j);co.push(v)}
  let n=0;for(let A=0;A<p;A++)for(let B=0;B<p;B++)for(let C=0;C<p;C++){
   let F=co.slice();for(let j=0;j<6;j++){let r=mod(F[j],pp),q=(F[j]-r)/pp;F[j]=r;if(j+2<6)F[j+2]+=q*BigInt(A);if(j+3<6)F[j+3]+=q*BigInt(B);if(j+4<6)F[j+4]+=q*BigInt(C)}
   let yes=F.every(v=>v===0n);ok(yes===(a===2?A===0&&B===0&&C===0:a===3?A===0:true),"digit");if(yes)n++;carry++;
  }
  let X=n*p*p,Y=p**5,E=p**(Math.min(a-1,4)+1),cy=a>=6?p**5*(p-2):0,k4=a===2?3*p**4:2*p**4+p**5,k5=a===2?p**3+3*p**4+4*p**5:2*p**4+6*p**5;
  let expected=a===2?2*p**2+p**3+6*p**4+5*p**5:a===3?p**3+5*p**4+8*p**5:a===4?5*p**4+9*p**5:a===5?4*p**4+10*p**5:4*p**4+(p+8)*p**5;
  ok(E+cy+k4+k5+X+Y===expected,"total");counts++;
 }
}
console.log(JSON.stringify({status:"PASS",tables,jacobi,valid,carry,counts}));
