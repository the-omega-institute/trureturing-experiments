const F=(a,b=1)=>[BigInt(a),BigInt(b)],eq=(a,b)=>a[0]*b[1]===b[0]*a[1],mul=(a,b)=>[a[0]*b[0],a[1]*b[1]],sub=(a,b)=>[a[0]*b[1]-b[0]*a[1],a[1]*b[1]],add=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]],div=(a,b)=>[a[0]*b[1],a[1]*b[0]];let n=0;const ck=b=>{if(!b)throw Error("bad "+n);n++};
for(let p=1;p<=20;p++)for(let q=1;q<=15;q++)for(let a=-5;a<=5;a++){
 const P=F(p,20),Q=F(q,20),A=F(a,10),B=sub(div(sub(P,Q),mul(P,Q)),A);
 const f=x=>mul(add(F(1),mul(P,x)),sub(F(1),mul(Q,x)));
 ck(eq(f(A),f(B)));
 // polynomial factor identity at a third rational candidate
 for(let x=-2;x<=2;x++){let X=F(x,10);ck(eq(sub(f(X),f(A)),mul(F(-1),mul(mul(P,Q),mul(sub(X,A),sub(X,B))))))}
}
for(let low=1;low<=10;low++)for(let high=low;high<=20;high++)for(let mid of [low,high])for(let u of [low,high])for(let v of [low,high])for(let x of [low,high])for(let y of [low,high]){
 if(u>=mid&&v>=mid&&x<=mid&&y<=mid)ck((u===mid&&v===mid)||(x===mid&&y===mid));
}
console.log("PASS",n);
