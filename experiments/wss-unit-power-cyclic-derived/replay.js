const assert=x=>{if(!x)throw Error("assert")};let panels=0,cyclic=0,residue=0,yfixed=0,contradictions=0,dim1=0,counts=0;
for(let p of [3,5,7]){
 const mod=x=>((x%p)+p)%p,add=(a,b)=>a.map((x,i)=>mod(x+b[i])),sub=(a,b)=>a.map((x,i)=>mod(x-b[i])),mul=(k,a)=>a.map(x=>mod(k*x)),eq=(a,b)=>a.every((x,i)=>x===b[i]),mat=(A,v)=>[mod(A[0]*v[0]+A[1]*v[1]),mod(A[2]*v[0]+A[3]*v[1])],prod=(A,B)=>[mod(A[0]*B[0]+A[1]*B[2]),mod(A[0]*B[1]+A[1]*B[3]),mod(A[2]*B[0]+A[3]*B[2]),mod(A[2]*B[1]+A[3]*B[3])],det=(a,b)=>mod(a[0]*b[1]-a[1]*b[0]),I=[1,0,0,1];
 const V=[];for(let a=0;a<p;a++)for(let b=0;b<p;b++)V.push([a,b]);const mats=[];for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)for(let d=0;d<p;d++)if(mod(a+d)===2%p&&mod(a*d-b*c)===1)mats.push([a,b,c,d]);
 function span(xs){let S=[[0,0]];for(let x of xs){let T=[];for(let a of S)for(let k=0;k<p;k++){let b=add(a,mul(k,x));if(!T.some(z=>eq(z,b)))T.push(b)}S=T};return S}
 for(let X of mats)for(let Y of mats){if(!eq(prod(X,Y),prod(Y,X)))continue;panels++;
  let X0=sub(X,I),Y0=sub(Y,I),iv=span([mat(X0,[1,0]),mat(X0,[0,1]),mat(Y0,[1,0]),mat(Y0,[0,1])]);
  for(let c of V){let orbit=[c,mat(X,c),mat(Y,c),mat(prod(X,Y),c)];if(!orbit.some(u=>orbit.some(v=>det(u,v)!==0)))continue;cyclic++;
   for(let k=1;k<p;k++)for(let z of iv){let v=add(mul(k,c),z);let gen=[v,mat(X,v),mat(Y,v),mat(prod(X,Y),v)];assert(gen.some(u=>gen.some(w=>det(u,w)!==0)));residue++;
    if(eq(mat(Y,v),v)){yfixed++;assert(eq(Y,I));assert(!eq(mat(X,v),v));contradictions++;}
   }
  }
 }
 for(let c=1;c<p;c++)for(let k=1;k<p;k++){assert(mod(k*c)!==0);dim1++}
 for(let d=3;d<=10;d++)for(let a=2;a<=8;a++){let M=Math.min(a-1,d-2),v=p;for(let j=1;j<=M;j++)v+=p**j*(p-1);assert(v===p**(M+1));counts++}
}
console.log(JSON.stringify({panels,cyclic,residue,yfixed,contradictions,dim1,counts}));
