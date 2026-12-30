// Exact BigInt cyclic determinant and four-circuit ratio controls.
const D=(a,b)=>a[0]*b[1]-a[1]*b[0],I=i=>(i+5)%5;
let checks=0;
for(let a=1n;a<=5n;a++)for(let b=1n;b<=4n;b++)for(let c=1n;c<=3n;c++){
 const v=[[1n,0n],[-2n,1n],[1n,-3n],[1n,3n],[-2n,-1n]].map(([x,y],i)=>[(a*x+b*y)*BigInt(i+1),(c*y)*BigInt(i+1)]);
 const d=v.map((w,i)=>D(w,v[I(i+1)])),e=v.map((w,i)=>-D(w,v[I(i+2)]));
 if([...d,...e].some(x=>x<=0n))throw Error("det sign");checks++;
 const r=v.map((_,i)=>{let z=Array(5).fill(0n);z[i]=d[I(i+1)];z[I(i+1)]=e[i];z[I(i+2)]=d[i];if([0,1].some(j=>z.reduce((s,k,l)=>s+k*v[l][j],0n)!==0n))throw Error("balance");checks++;return z});
 for(let p=1n;p<=4n;p++)for(let q=1n;q<=3n;q++)for(let h=0n;h<=2n;h++)for(let j=0n;j<=2n;j++){
 const l=[p,q,p+q,h,j],H=(i,k)=>l.reduce((s,x,m)=>s+x*r[m][i]*r[m][k],0n);
 for(let i=0;i<3;i++){let k=i+1,z=i+2;if(!(H(i,k)*H(k,z)>H(i,z)*H(k,k)))throw Error("deficiency");checks++}
 if(j>0n){if(!(H(0,4)*H(1,2)>H(0,2)*H(1,4)))throw Error("strict R4");checks++}
 if(h>0n){if(!(H(0,4)*H(2,3)>H(2,4)*H(0,3)))throw Error("strict R3");checks++}
 if((h===0n)!==(j===0n)){let [x,y]=h===0n?[0,3]:[1,4];if(H(x,y)!==0n)throw Error("missing pair");checks++}
 }
}
console.log("PASS",checks)
// Exact floor contradiction. Use common rational scale denominator q:
// δ=d/q, A=a/q, B=b/q, r²=R/q².
// C=(a²+d*R/q)/(b*q); choose R=q*rr so C=(a²+d*rr)/(b*q).
// D=(d*b+h)/(a*q), h>0, giving AD>δB.
let floorChecks=0;
for(let q=3n;q<=16n;q++)for(let d=2n;d<q;d++)for(let a=1n;a<d;a++)for(let b=1n;b<=4n;b++)for(let rr=1n;rr<=3n;rr++)for(let h=1n;h<=3n;h++){
 const Cnum=a*a+d*rr, Cden=b*q, Dnum=d*b+h,Dden=a*q;
 // DC > δ A + δ r² = (d*a+d*rr)/(q²).
 if(!(Dnum*Cnum*q*q>(d*a+d*rr)*Dden*Cden))throw Error("floor obstruction");
 floorChecks++;
}
console.log("PASS floor",floorChecks);
