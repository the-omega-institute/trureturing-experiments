let n=0;const ck=b=>{if(!b)throw Error("bad "+n);n++};for(let a=1n;a<=20n;a++)for(let b=1n;b<=15n;b++)for(let c=1n;c<=10n;c++){
 // Generic cyclic Plucker strict inequalities with positive magnitudes.
 const D0=a,D1=b,D2=c,Dm=a+b,E0=1n,E1=D0*D2+1n,Em=Dm*D1+1n;
 const l0=a+b,l1=b+c,lm=c+a;
 const outer=l0*D0*D1, left=l0*D1*E0+lm*Em*Dm,right=l0*D0*E0+l1*D2*E1,diag=l0*E0*E0+lm*Dm*Dm+l1*D2*D2;
 ck(Em*E0>Dm*D1&&E0*E1>D0*D2);ck(left*right>outer*diag);
 // Interpolation contradiction with zero cross.
 const q0=a,q1=a+b,q2=a+b+c,q3=a+2n*b+c;
 ck((q3-q2)*q0<(q3-q0)*q1);
 ck((q3-q2)*q0<(q3-q2)*q1);
 // Upper neighbor coefficient beta=(Q3-Q5)/(Q4-Q5) gives beta*Q4<Q3 since Q5>0.
 const Q5=a,Q3=a+b,Q4=a+b+c;ck((Q3-Q5)*Q4<Q3*(Q4-Q5));
}
console.log("PASS",n);
