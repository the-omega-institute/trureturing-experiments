// Exact rational tail control for AHNR Problem 8.6, minimum-degree-seven subclass.
// Mathematical argument: trureturing-source-theories PR #2099.
// This finite arithmetic replay is not a proof of the infinite stochastic construction.
"use strict";
const J=512n,p=217n,q=242n,d=q-p;
const numer=2048n*p**J*((J+1n)*q*d+p*q);
const den=q**J*d*d;
if(!(2n*numer<den))throw Error("tail");
console.log({J:String(J),rho:"217/242",C:1024,kernelFactor:2,
  numeratorDigits:String(numer).length,denominatorDigits:String(den).length,
  tailLessHalf:true,ratioMarginBitLength:(den-2n*numer).toString(2).length});
