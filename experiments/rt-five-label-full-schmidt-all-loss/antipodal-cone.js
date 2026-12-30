let n=0;const ck=b=>{if(!b)throw Error("bad "+n);n++};
for(let P=1n;P<=8n;P++)for(let Q=1n;Q<=7n;Q++)for(let tr=-3n;tr<=3n;tr++)for(let ts=-3n;ts<=3n;ts++)for(let l=0n;l<=4n;l++)for(let m=0n;m<=4n;m++){
 const R=l*tr+m*ts;
 // scale pair coordinate by P Q to keep all integers; minimal compensation + slack
 const z1=Q+(R<0n?-Q*R:0n),z2=P+(R>0n?P*R:0n);ck(P*z1-Q*z2+P*Q*R===0n);
 if(tr*ts>=0n){const r1=tr<0n?-Q*tr:0n,r2=tr>0n?P*tr:0n,s1=ts<0n?-Q*ts:0n,s2=ts>0n?P*ts:0n;ck(z1===Q+l*r1+m*s1&&z2===P+l*r2+m*s2)}
 if(tr>0n&&ts<0n){
  let A=-ts,B=tr;ck(A*tr+B*ts===0n);
  // scaled lambda/mu decompose into mixed zero ray and one extreme.
  if(l*B>=m*A){let x=l*B-m*A,y=m;ck(x>=0n&&x+y*A===l*B&&y*B===m*B)}
  else{let x=m*A-l*B,y=l;ck(x>=0n&&y*A===l*A&&x+y*B===m*A)}
 }
}
for(let a=1n;a<=15n;a++)for(let b=1n;b<=10n;b++){
 const i=[a,b],j=[a,-b],k=[2n*a,0n],l=[-3n*a,0n],dot=(x,y)=>x[0]*y[0]+x[1]*y[1],u=[0n,2n*b];ck(dot(u,k)===0n&&dot(u,l)===0n);ck(dot(i,k)===dot(j,k)&&dot(i,l)===dot(j,l));
}
// Generator-support union: pair1+4 requires R0/R5 crossed with R4/R*.
const R0=3,R4=14,R5=21,Rs=28,pop=x=>{let c=0;for(;x;x&=x-1)c++;return c};
for(const a of [R0,R5])for(const b of [R4,Rs]){let q=a|b;ck((q&9)===9);ck((pop(q)<=4)===(q===15||q===29))}
for(const a of [R0,R4])for(const b of [R5,Rs]){let q=a|b;ck((q&18)===18);ck((pop(q)<=4)===(q===23||q===30))}
for(let a=-12n;a<=12n;a++)for(let b=-12n;b<=12n;b++)for(let c=-12n;c<=12n;c++)if(b>a&&a>c){/* normalized A4>A3>A5, signs of actual a4,a5 follow positive transverse */ck(b>0n||c<0n)}
console.log("PASS",n);
