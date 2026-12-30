// Exact BigInt endpoint interpolation, positive-floor bound and determinant controls.
let n=0;
for(let q1=1n;q1<=5n;q1++)for(let q2=q1+1n;q2<=12n;q2++)for(let d1=1n;d1<=6n;d1++)for(let d2=1n;d2<6n;d2++){
 // d1,d2 denominators 6, r=(d1*q2-6*q1)/((6-d2)*q2)
 if(d1*d2*q2<36n*q1)continue;
 let rn=d1*q2-6n*q1,rd=(6n-d2)*q2;
 if(rn*6n<d1*rd)throw Error("r lower");n++;
 for(let qe=q1;qe<=q2;qe++){let v=q2-q1,u=qe-q1;
  // Delta denominator 6*v*rd.
  let del=(v-u)*(6n-d1)*q1*rd-u*(6n-d2)*q2*rn+6n*v*qe*rn;
  let formula=6n*v*q1*rd-d1*v*qe*rd+6n*v*qe*rn;
  if(del!==formula||del<6n*v*q1*rd)throw Error("middle positive defect");n++;
 }
 if(d2*q2*rn<6n*q1*rd)throw Error("later defect");n++;
}
for(let q3=1n;q3<=6n;q3++)for(let q4=q3+1n;q4<=10n;q4++)for(let qe=q3;qe<=q4;qe++)for(let d4=1n;d4<=6n;d4++){
 let v=q4-q3,u=qe-q3;
 // D3*x3=-(d4*q4-q3)*x4 under denominator6.
 if(-(v-u)*(d4*q4-6n*q3)+u*(6n-d4)*q4!==v*(6n*qe-d4*q4))throw Error("last interp");n++;
}
for(let a=2n;a<=7n;a++)for(let b=1n;b<=6n;b++)for(let Q1=1n;Q1<=7n;Q1++)for(let Q2=Q1+1n;Q2<=10n;Q2++)for(let h=1n;h<=Q1;h++){
 if((a-1n)*b-a*(b+1n)!==-a-b)throw Error("negative det");
 if(Q1*Q2-(Q1-h)*Q2!==h*Q2||h*Q2<=0n)throw Error("positive block");n++;
}
console.log("PASS",n);
