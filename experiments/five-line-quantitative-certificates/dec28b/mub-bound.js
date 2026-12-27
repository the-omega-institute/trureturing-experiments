let panels=0,feasible=0;for(let l=0n;l<=192n;l++)for(let k=0n;k<=192n;k++){let s=l+k;let lhs=(384n-l-3n*k)**2n-4n*l*(3n*k-96n);let rhs=(4n*k-240n-s)**2n+89856n-864n*s;if(lhs!==rhs)throw Error("identity");if(lhs<=0n){feasible++;if(s<104n)throw Error("bound")}panels++}console.log({panels,feasible});

