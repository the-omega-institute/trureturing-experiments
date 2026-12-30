let n=0;const ck=b=>{if(!b)throw Error("bad "+n);n++},det=(x,y)=>x[0]*y[1]-x[1]*y[0];
for(let a=1n;a<=12n;a++)for(let b=1n;b<=10n;b++)for(let c=1n;c<=8n;c++){
 // Four vectors with price-cyclic adjacent determinants positive, skip negative.
 const u2=[a,b],u3=[-a,-2n*b],u4=[2n*a,b],u0=[-a,b]; // signs vary; universal Plucker exact regardless
 ck(det(u2,u3)*det(u4,u0)-det(u2,u4)*det(u3,u0)+det(u2,u0)*det(u3,u4)===0n);
 // Positive magnitude controls for E2 E3=Delta2 Delta4+E0 Delta3.
 const D2=a,D4=b,D3=c,E0=a+b,E2=1n,E3=D2*D4+E0*D3;
 ck(D2*D4<E2*E3);
 const l2=a+b,l3=b+c,l4=c+a,D0=a+1n,E4=b+1n;
 const H03=l3*D3*D4,H34=l3*D4*E3+l2*E2*D2,H04=l3*D3*E3+l4*D0*E4;
 ck(H03*H34===(l3*D3*E3)*(l3*D4*D4)+l3*D3*D4*l2*E2*D2);
 // If H33<=1 after common scale S=diagonal subtotal, product is strictly below H04.
 const S=l3*D4*D4+l2*E2*E2;ck(H03*H34<H04*S);
}
console.log("PASS",n);
