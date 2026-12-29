const assert=x=>{if(!x)throw Error("assert")};let binomial=0,powers=0,unit=0;
for(let p of [3n,7n,11n,13n])for(let e=2n;e<=7n;e++){let P=p**e,bin=P*(P-1n)/2n;assert(bin%P===0n);binomial++;
 for(let j=1n;j<=e;j++){let R=p**j;assert(P%R===0n&&bin%R===0n);powers+=2;
  for(let k=1n;k<p;k++)for(let x=0n;x< (R<200n?R:200n);x++){assert((k*x)%R!==0n||x===0n);unit++;}
 }}
console.log(JSON.stringify({binomial,powers,unit}));
