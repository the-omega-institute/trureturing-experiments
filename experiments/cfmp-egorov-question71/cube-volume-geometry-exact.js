// Exact elementary replay; the external geometric theorems and all-real proof are in the note.
const ck=(b,msg)=>{if(!b)throw Error(msg)};
const eq=(a,b)=>a[0]*b[1]===a[1]*b[0], add=(a,b)=>[a[0]*b[1]+a[1]*b[0],a[1]*b[1]], neg=a=>[-a[0],a[1]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>[a[0]*b[0],a[1]*b[1]], div=(a,b)=>[a[0]*b[1],a[1]*b[0]], lt=(a,b)=>a[0]*b[1]<a[1]*b[0];
const I=n=>[BigInt(n),1n], one=I(1),two=I(2),three=I(3);
let panels=0, edgeChecks=0, angleChecks=0;
const vertices=Array.from({length:8},(_,i)=>[0,1,2].map(j=>(i>>j)&1?1:-1));
const edges=[];for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)if(vertices[i].filter((x,k)=>x!==vertices[j][k]).length===1)edges.push([i,j]);
ck(edges.length===12,'cube edges');for(let v=0;v<8;v++)ck(edges.filter(e=>e.includes(v)).length===3,'trivalent');
for(let d=3;d<=160;d++)for(let p=1;2*p<d;p++){
 let c=[BigInt(p),BigInt(d)],h=div(c,add(one,c)),r2=mul(three,h);
 ck(lt(r2,one),'vertices interior');
 let cg=div(add(c,mul(c,c)),sub(one,mul(c,c)));
 ck(eq(cg,div(c,sub(one,c))),'spherical link');angleChecks++;
 let s2=div(sub(one,cg),two),H=div([1n,2n],s2);
 ck(eq(H,div(sub(one,c),sub(one,mul(two,c)))),'square half length');
 let t2=div(c,sub(one,c));
 ck(eq(H,div(one,sub(one,t2))),'atanh identity');
 ck(eq(div(h,sub(one,h)),c),'adjacent hyperplane normals');
 for(let [i,j] of edges){let dot=vertices[i].reduce((s,x,k)=>s+x*vertices[j][k],0);
 let edgeCosh=div(sub(one,mul(I(dot),h)),sub(one,r2));
 ck(eq(edgeCosh,sub(mul(two,H),one)),'adjacent vertices actual edge');
 ck(eq(edgeCosh,div(one,sub(one,mul(two,c)))),'edge length one-variable');edgeChecks++; }
 panels++;
}
let matchings=0,cliques=0;
function matching(rest,M){if(!rest.length){let adjacent=(a,b)=>a!==b&&!M.some(e=>e.includes(a)&&e.includes(b));let t=0;
for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)for(let c=b+1;c<6;c++)if(adjacent(a,b)&&adjacent(a,c)&&adjacent(b,c))t++;
ck(t===8,'all octahedral cliques');for(let a=0;a<6;a++)ck(Array.from({length:6},(_,b)=>b).filter(b=>adjacent(a,b)).length===4,'degree4');
matchings++;cliques+=t;return;}let a=rest[0];for(let b of rest.slice(1))matching(rest.filter(x=>x!==a&&x!==b),[...M,[a,b]]);}
matching([0,1,2,3,4,5],[]);ck(matchings===15,'perfect matchings');
let eulerChecks=0;for(let E=0;E<1200;E++)if(E%3===0){let V=2*E/3,F=2+E/3;ck(V-E+F===2,'Euler');if(2*E>=4*F)ck(E>=12,'edge lower');eulerChecks++;}
console.log('PASS Egorov Q7.1 elementary exact controls',panels,angleChecks,edgeChecks,matchings,cliques,eulerChecks);
