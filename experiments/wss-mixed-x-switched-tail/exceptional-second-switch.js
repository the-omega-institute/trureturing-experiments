// Exact deterministic finite arithmetic replay (no external imports).
"use strict";
let seed=1234567, checks=0, panels=0;
function random(p){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%p;}
function run(p,e){
const mod=x=>((x%p)+p)%p, idx=x=>((x%e)+e)%e;
const key=(a,b,c)=>(a*e+b)*e+c;
const D=Array(e**3).fill(null), F=Array(e**3).fill(null);
const perm=(a,b,c)=>[[a,b,c],[a,c,b],[b,c,a],[b,a,c],[c,a,b],[c,b,a]];
let dcount=0, fcount=0;
for(let a=0;a<e;a++)for(let b=a;b<e;b++)for(let c=b;c<e;c++){
 if(D[key(a,b,c)]!==null)continue;
 const d=random(p);dcount++;
 for(let s=0;s<e;s++)for(const [x,y,z] of perm(idx(a+s),idx(b+s),idx(c+s)))D[key(x,y,z)]=d;
}
function assert(q,msg){if(!q)throw Error(msg);checks++;}
let total=0;for(let b=0;b<e;b++)for(let c=0;c<e;c++)total+=D[key(0,b,c)];
for(let a=0;a<e;a++)D[key(a,a,a)]=mod(D[key(a,a,a)]+1-total);
const lam=Array.from({length:e},(_,b)=>mod(Array.from({length:e},(_,c)=>D[key(0,b,c)]).reduce((s,x)=>s+x,0)));
assert(mod(lam.reduce((s,x)=>s+x,0))===1,"norm");
for(let a=0;a<e;a++)for(let b=a;b<e;b++)for(let c=b;c<e;c++){
 if(F[key(a,b,c)]!==null)continue;
 let r=0,t=0;
 if(a===c){}else if(a===b){r=random(p);t=mod(-r);fcount++;}
 else if(b===c){t=random(p);fcount++;}
 else{r=random(p);t=random(p);fcount+=2;}
 const init=[r,mod(-r),t,mod(-t),mod(-r-t),mod(r+t)];
 // for a=a<c, permutations duplicate; t=-r so F(c,a,a)=0.
 // for a<b=b, r=0; F(b,a,b)=-t.
 const P=perm(a,b,c);
 for(let h=0;h<6;h++){
 let [x,y,z]=P[h], value=init[h];const first=value;
 for(let s=0;s<e;s++){
 let j=key(x,y,z);assert(F[j]===null||F[j]===value,"transport consistency");F[j]=value;
 value=mod(value-((z===e-1?1:0)-(y===e-1?1:0))*D[j]);x=idx(x+1);y=idx(y+1);z=idx(z+1);
 }assert(value===first,"orbit close");
 }
}
assert(dcount===(e+1)*(e+2)/6&&fcount===(e*e-1)/3,"dimensions");
// Invert pairing C, whose matrix C(v_a,w_b)=lambda_{b-a}.
let M=Array.from({length:e},(_,a)=>Array.from({length:2*e},(_,b)=>b<e?lam[idx(b-a)]:+(b-e===a)));
for(let j=0;j<e;j++){let k=j;while(k<e&&!M[k][j])k++;assert(k<e,"perfect");[M[k],M[j]]=[M[j],M[k]];let f=1;while(mod(f*M[j][j])!==1)f++;M[j]=M[j].map(x=>mod(x*f));for(let i=0;i<e;i++)if(i!==j){const v=M[i][j];M[i]=M[i].map((x,k)=>mod(x-v*M[j][k]));}}
const fromTensor=(tensor,b,c)=>Array.from({length:e},(_,j)=>mod(Array.from({length:e},(_,a)=>M[j][e+a]*tensor[key(a,b,c)]).reduce((s,x)=>s+x,0)));
for(let a=0;a<e;a++)for(let b=0;b<e;b++)for(let c=0;c<e;c++){
 const j=key(a,b,c);
 assert(D[j]===D[key(b,a,c)]&&D[j]===D[key(a,c,b)],"D symmetry");
 assert(D[j]===D[key(idx(a+1),idx(b+1),idx(c+1))],"D invariance");
 assert(mod(F[j]+F[key(a,c,b)])===0&&mod(F[j]+F[key(b,c,a)]+F[key(c,a,b)])===0,"F Jacobi");
 assert(F[key(idx(a+1),idx(b+1),idx(c+1))]===mod(F[j]-((c===e-1?1:0)-(b===e-1?1:0))*D[j]),"seam");
}
const H=Array.from({length:e},(_,b)=>Array.from({length:e},(_,c)=>fromTensor(D,b,c)));
const V=Array.from({length:e},(_,b)=>Array.from({length:e},(_,c)=>fromTensor(F,b,c)));
for(let b=0;b<e;b++)for(let j=0;j<e;j++)assert(mod(H[b].reduce((s,v)=>s+v[j],0))===+(b===j),"marked w");
for(let b=0;b<e;b++)for(let c=0;c<e;c++)for(let j=0;j<e;j++){
 let B=idx(b+1),C=idx(c+1),J=idx(j-1);
 assert(H[B][C][j]===H[b][c][J],"cross alpha");
 assert(mod(V[B][C][j]+((c===e-1?1:0)-(b===e-1?1:0))*H[B][C][j])===V[b][c][J],"actual alpha");
 assert(mod(V[b][c][j]+V[c][b][j])===0,"B alt");
 let bb=mod(Array.from({length:e},(_,l)=>lam[idx(l-j)]*H[b][c][l]).reduce((s,x)=>s+x,0));
 assert(bb===D[key(j,b,c)],"recover");
}
panels++;
}
for(let p of [7,11,13])for(let n=0;n<4;n++)run(p,p);
run(7,49);
console.log("PASS "+panels+" panels; "+checks+" exact controls");
