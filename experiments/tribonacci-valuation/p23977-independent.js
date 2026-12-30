const p=23977n,q=23347n,P=p*p,s=14700n;
const mod=(x,m)=>(x%m+m)%m;
const check=(b,m)=>{if(!b)throw Error(m)};
for(let i=2n;i*i<=p;i++)check(p%i!==0n,"prime");
const step=(v,m)=>[v[1],v[2],mod(v[0]+v[1]+v[2],m)];
const back=(v,m)=>[mod(v[2]-v[1]-v[0],m),v[0],v[1]];
let V=[[1n,0n,0n],[0n,1n,0n],[0n,0n,1n]],w=[0n,1n,1n],zeros=[];
for(let i=0n;i<q;i++){
if(w[0]%p===0n)zeros.push(String(i));
V=V.map(v=>step(v,P));w=step(w,P);
}
let C=V[0].map((_,i)=>V.map(v=>v[i]));
check(C.every((r,i)=>r.every((x,j)=>x%p===(i===j?s:0n))),"scalar");
check(s**3n%p===1n&&s!==1n,"order3");
const expected=["0","23330","23343","23346"];
check(zeros.length===4&&zeros.every((x,i)=>x===expected[i]),"zeros");
let anchors=[0,-17,-4,-1],slopes=[],anchorVecs=[];
for(let a of anchors){let v=[0n,1n,1n];for(let i=0;i<-a;i++)v=[v[2]-v[1]-v[0],v[0],v[1]];
check(v[0]===0n,"anchor zero");
anchorVecs.push(v.map(String));
let value=C[0].reduce((z,c,i)=>z+c*v[i],0n);value=mod(value,P);
check(value%p===0n&&value!==0n,"slope");
slopes.push(String(value/p));
}
check(JSON.stringify(slopes)===JSON.stringify(["11581","11850","8231","9906"]),"exact slope");
let W=[[1n,0n,0n],[0n,1n,0n],[0n,0n,1n]];
for(let i=0n;i<q;i++)W=W.map(v=>back(v,P));
let D=W[0].map((_,i)=>W.map(v=>v[i]));
let inverseSlopes=anchorVecs.map(v=>mod(D[0].reduce((z,c,i)=>z+c*BigInt(v[i]),0n),P)/p);
check(inverseSlopes.every(x=>x!==0n),"inverse slope");
console.log(JSON.stringify({matrix:C.map(r=>r.map(String)),zeros,slopes,anchorVecs,inverseSlopes:inverseSlopes.map(String),status:"PASS"}))
