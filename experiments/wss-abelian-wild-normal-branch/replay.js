const assert=(x,m)=>{if(!x)throw Error(m)};let maps=0,restr=0,grades=0,profiles=0,diffs=0;
for(let p0 of [3,7,11,13]){let p=BigInt(p0),q=p-1n;
for(let d=2;d<=4;d++){let N=p**BigInt(d),A=p**BigInt(d-1),K=new Set();for(let t=0n;t<p;t++){let mu=t*A;assert(mu*p%N===0n&&mu%p===0n,"torsion");maps++;
for(let j=1;j<d;j++)assert(mu%(p**BigInt(j))===0n,"common lower quotient"),restr++;
let key=String(mu);assert(!K.has(key),"distinct normalized kernels");K.add(key);
for(let j=0;j<d;j++){let v=p**BigInt(j);assert(N/v===p**BigInt(d-j)&&p+BigInt(j)*q+1n===BigInt(j+1)*q+2n,"grade");grades++}
}
for(let a=2;a<=5;a++){let s=a-1+d,n=q*p**BigInt(s),J=[];for(let i=1;i<a;i++)J.push(BigInt(i)*q);for(let j=0;j<d;j++)J.push(p+BigInt(j)*q);J.sort((a,b)=>a<b?-1:1);assert(new Set(J.map(String)).size===s,"distinct jumps");let t=0n,W=p**BigInt(s),dnum=(n-1n)*q,lower=0n,delta=n-1n;for(let j of J){let du=j-t;dnum+=du*(n-n/W);let dl=0n;
dl=du*(n/W)/q; // actually lower dℓ = du/q*(n/W); n/W divisible q
assert(du*(n/W)%q===0n,"lower integer");delta+=dl*(W-1n);lower+=dl;W/=p;t=j;profiles++}
assert(W===1n&&delta*q===dnum&&delta<=(BigInt(s)+1n)*n-1n,"different");diffs++}}
}text({maps,restr,grades,profiles,diffs});
