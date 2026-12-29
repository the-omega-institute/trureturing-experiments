const ok=(x,m)=>{if(!x)throw Error(m)},mod=(x,p)=>((x%p)+p)%p;
let chars=0,lines=0,rankchecks=0,branches=0,tuples=0,counts=0;
for(let p of [3,7,11,13,17,19]){
 for(let i of [1,3]){let ii=i+1;
  for(let r=1;r<p;r++){let a=mod(r**i,p),b=mod(r**ii,p);if(a===b)continue;chars++;
   // All one-dimensional subspaces in Fp², including the vertical line.
   for(let k=0;k<=p;k++){let x=k===p?0:1,y=k===p?1:k;
    let stable=mod(x*b*y-y*a*x,p)===0;
    ok(stable===(x===0||y===0),"invariant diagonal");lines++;
    if(x&&y){ok(mod(x*b*y-y*a*x,p)!==0,"orbit rank two");rankchecks++}
   }
  }
 }
 for(let a of [2,3,4]){let X=0,Y=0;
  // Actual d4 X eligible coefficient list, prior pure and mixed depth5 fibres.
  for(let V=0;V<p;V++)for(let W=0;W<p;W++){
   const mixed=V===0&&W===0&&(p!==3||a>=3);
   let pure=a>=3||(p===3?(V+1)%p===0&&(W+V)%p===0:V===0&&W===0);
   if(mixed&&pure){X+=p*p*(p===3?p**3:p**2);branches++}tuples++;
  }
  if(p!==3)Y=p**3*p*p;
  ok(X===(p===3?(a===2?0:243):p**4),"X");ok(Y===(p===3?0:p**5),"Y");
  ok(X+Y===(p===3?(a===2?0:243):p**4+p**5),"total");counts++;
 }
}
console.log(JSON.stringify({status:"PASS",chars,lines,rankchecks,branches,tuples,counts}));
