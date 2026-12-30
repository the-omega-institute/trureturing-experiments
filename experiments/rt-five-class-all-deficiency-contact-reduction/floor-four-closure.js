// Exact floor-four coordinate inequalities and reconstruction.
let n=0;
for(let A=1n;A<=8n;A++)for(let B=1n;B<=8n;B++)for(let d=1n;d<=5n;d++)for(let Y=0n;Y<=6n;Y++)for(let X=-7n;X<=7n;X++){
 // C=(A²+d)/B, y=Y, x=X, all integers except C.
 const Cn=A*A+d,Cd=B;
 const eff=X*Cn-A*Y*Cd;
 if(eff<0n&&Y>0n){let dot=-A*X+B*Y;if(!(dot>0n&&dot*Cn>d*Y*Cd))throw Error("positive mandatory pair");n++}
 for(let z=1n;z<=3n;z++){let j=2n;let cN=(B*z+Y*j)*Cd;if(!(cN>0n))throw Error("transverse");let ax=(-A*z+X*j)*Cn-A*cN;let red=-A*(Cn+B*Cd)*z+eff*j;if(ax!==red)throw Error("axial reconstruction");n++}
}
console.log("PASS",n);
