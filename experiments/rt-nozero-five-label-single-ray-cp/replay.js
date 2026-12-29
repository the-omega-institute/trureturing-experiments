const assert=x=>{if(!x)throw Error("assert")};let price=0,gains=0,elims=0,panels=0,pivots=0;
for(let b=1;b<=9;b++)for(let x=b+1;x<=12;x++)for(let a=x+1;a<=15;a++)for(let z=1;z<=20;z++){
 let lhs=b*Math.min(x,z),rhs=z<=x?Math.min(a,z)*b:x*Math.min(b,z);
 assert(lhs===rhs);price++;
}
for(let d=10;d<=60;d++)for(let a=19;a<=21;a++)for(let z=9;z<=11;z++)for(let x=9;x<=11;x++)for(let f=0;f<=1;f++){
 let C=l=>(d-1)*10+l;assert(C(a)*C(z)>C(x)*C(f));gains++;
}
// integer transverse balance with beta=1; choose diagonal coefficients A=B=1.
for(let H=1;H<=5;H++)for(let alpha=1;alpha<=5;alpha++)for(let Z=1;Z<=5;Z++)for(let zeta=0;zeta<=4;zeta++)for(let x=1;x<=5;x++)for(let z=1;z<=5;z++){
 let y=alpha*x+zeta*z,tot=H*(x+y)+Z*z,a=Math.floor(tot/2),b=tot-a;
 assert(alpha*x-y+zeta*z===0&&a+b-H*x-H*y-Z*z===0);assert(a+b===H*(1+alpha)*x+(Z+H*zeta)*z);elims++;
}
let vec=[];for(let a=0;a<=4;a++)for(let b=0;b<=4;b++)for(let x=0;x<=a+b;x++){let z=a+b-x;if(a+b)vec.push([a,x,b,z]);}
for(let i=0;i<vec.length;i++)for(let j=i;j<vec.length;j++)for(let k=j;k<vec.length;k+=7){
 const Q=[vec[i],vec[j],vec[k]],F=Array.from({length:4},(_,a)=>Array.from({length:4},(_,b)=>Q.reduce((s,v)=>s+v[a]*v[b],0)));
 if(F.some((r,a)=>r[a]===0))continue;panels++;
 if(F[0][2]*F[1][3]<F[0][3]*F[1][2])continue;
 let ok=false;for(let a=0;a<4;a++){let yes=true;for(let b=0;b<4;b++)if(b!==a)for(let c=b+1;c<4;c++)if(c!==a)if(F[b][c]*F[a][a]<F[b][a]*F[a][c])yes=false;if(yes)ok=true;}
 assert(ok);pivots++;
}
console.log(JSON.stringify({price,gains,elims,panels,pivots}));
