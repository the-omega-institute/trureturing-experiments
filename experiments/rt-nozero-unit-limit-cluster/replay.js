// Exact controls of nozero unit-limit theorem; not physical rows.
const assert=b=>{if(!b)throw Error('assert')};
let ordered=0,cut=0,grids=0,patterns=0,angle=0,sets=0,strict3=0,cross4=0;
for(let h1=1n;h1<=6n;h1++)for(let h2=h1;h2<=8n;h2++)for(let h3=h2;h3<=10n;h3++)for(let h4=h3;h4<=12n;h4++){
 const h=[h1,h2,h3,h4];for(let j=0;j<3;j++)for(let a=0;a<=j;a++)for(let b=j+1;b<4;b++){assert(h[b]*h[j]>=h[a]*h[j+1]);cut++}
 for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)for(let c=b+1;c<4;c++){assert(h[b]*h[c]*h[a]===h[c]*h[a]*h[b]);ordered++}
}
const D=(a,b,h)=>2n*(a*a*b-2n*a*a*h+a*b*b-4n*a*b*h+4n*a*h*h-2n*b*b*h+4n*b*h*h-2n*h*h*h);
for(let h=1n;h<=24n;h++)for(let p=0n;p<=h;p++)for(let q=0n;q<=h;q++)for(let r=0n;r<=h;r++){
 assert(D(p+q,r,h)-D(q,r,h)===2n*p*(r-2n*h)*(p+2n*q+r-2n*h));
 assert(D(p,q,h)-D(q,r,h)===2n*(p-r)*(q-2n*h)*(p+q+r-2n*h));grids++;
 if(D(p,q,h)||D(q,r,h)||D(p+q,r,h)||D(p,q+r,h))continue;
 if(p===0n&&!(q===h&&r===0n)||r===0n&&!(q===h&&p===0n))continue; // antipodal dot-sum identities
 assert(p===h&&q===0n&&r===h||p===0n&&q===h&&r===0n);patterns++;
}
for(let d=1n;d<=40n;d++)for(let u=0n;u<=d;u++)for(let v=0n;v<=d;v++){
 let A=d*d-u*u,B=d*d-v*v,C=2n*d*u,E=2n*d*v,F=d*d+u*u,H=d*d+v*v;
 let c=A*B-C*E;if(c<=0n)continue;
 assert(A*H+B*F>=F*H+c);assert(2n*F*H-A*H-B*F<F*H+c);angle++;
}
let dirs=[[1n,0n,1n],[0n,1n,1n],[-1n,0n,1n],[0n,-1n,1n]];
for(let z of [[3n,4n,5n],[5n,12n,13n]])for(let sw of [false,true])for(let a of [-1n,1n])for(let b of [-1n,1n])dirs.push([a*z[sw?1:0],b*z[sw?0:1],z[2]]);
const dot=(u,v)=>u[0]*v[0]+u[1]*v[1];
function rec(a,i){if(a.length>0){sets++;assert(a.length<=4);const antipode=a.some((u,i)=>a.some((v,j)=>i<j&&dot(u,v)===-u[2]*v[2]));
 if(a.length===3&&!antipode)strict3++;if(a.length===4){assert(a.every(u=>a.some(v=>dot(u,v)===-u[2]*v[2])));cross4++;}}
 for(let j=i;j<dirs.length;j++)if(a.every(u=>dot(u,dirs[j])<=0n))rec([...a,dirs[j]],j+1);}
rec([],0);
console.log(JSON.stringify({ordered,cut,grids,patterns,angle,sets,strict3,cross4}));
