const assert=x=>{if(!x)throw Error("assert")};let panels=0,active=0,floor=0,nonnegative=0,positive=0,equality=0,caps=0;
for(let q=2;q<=24;q++)for(let p=1;p<q;p++)for(let gi=0;gi<=p;gi++)for(let gj=0;gj<=p;gj++){
 if((q-p)**2<=gi*gj){assert(2*p>=q);floor++;if(2*p===q){assert(gi===p&&gj===p);equality++;}}
 for(let c=p+1;c<=2*q;c++){
  if((c-q)**2>gi*gj)continue;panels++;
  for(let k=1;k<=3;k++)for(let ni=1;ni<=3;ni++)for(let nj=1;nj<=3;nj++){
   let d=nj*Math.min(nj,k),di=ni*Math.min(ni,k);
   if(di*(q+gi-p)>q||k*ni*(c*c-p*p)+d*p*(q+gj-p)>p*q)continue;
   caps++;assert(c*c<=p*(2*p-gj));assert(2*p>q);active++;
   if(c>=q){assert(2*p*p>=q*q);nonnegative++;}if(c>q){assert(2*p*p>q*q);positive++;}
  }
 }
}
assert(equality>0&&active>0&&nonnegative>0&&positive>0);
console.log(JSON.stringify({panels,active,floor,nonnegative,positive,equality,caps}));
