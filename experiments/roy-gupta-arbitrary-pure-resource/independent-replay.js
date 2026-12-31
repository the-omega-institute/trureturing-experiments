// Exact independent combinatorial replay of Roy--Gupta source-model Choi marginals.
// Node.js integer arithmetic only; all indices <= 32768 except uniform total <=32768.
let panels=0,states=0,diag=0,off=0,comps=0,uniformPanels=0,uniformCount=0;
function mul(a,b,d,poly){let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&d)a^=poly}return r}
function tuple(n,d,m){let h=[];for(let j=0;j<m;j++){h.push(n%d);n=Math.floor(n/d)}return h}
function pack(h,d){let n=0;for(let j=h.length-1;j>=0;j--)n=n*d+h[j];return n}
function omit(x,i){return x.filter((_,j)=>j!==i)}
for(let [d,poly] of [[2,3],[4,7],[8,11],[16,19]])for(let m=2;m<=7;m++){
 let D=d**m,L=d**(m-1);if(D>32768||d===2&&m%2===0)continue;
 let w=Array(m).fill(1);if(m%2===0)w[0]=2;
 let wsum=w.reduce((a,b)=>a^b,0);if(!wsum)throw Error("wsum");
 let H=[];for(let k=0;k<L;k++){let h=tuple(k,d,m-1),u=0;for(let j=0;j<m-1;j++)u^=mul(w[j],h[j],d,poly);h.push(u);H.push(h)}
 let seen=new Uint8Array(D);
 for(let a=0;a<d;a++){
  let xh=H.map(h=>h.map(x=>x^a));
  for(let x of xh){let id=pack(x,d);if(seen[id])throw Error("duplicate");seen[id]=1;states++}
  for(let i=0;i<m;i++){
   let count=new Uint8Array(L);for(let x of xh){let id=pack(omit(x,i),d);if(count[id])throw Error("bad diagonal");count[id]=1;diag++}
   if(count.some(x=>x!==1))throw Error("coverage");comps++;
   for(let aa=0;aa<d;aa++)if(a!==aa)for(let h of H){if((h[i]^a)===(h[i]^aa))throw Error("offdiag survives");off++}
  }
 }
 if(seen.some(x=>x!==1))throw Error("not full");
 panels++;
}
for(let m=2;m<=14;m+=2){let D=2**m,seen=new Uint8Array(2*D);
 for(let a=0;a<2;a++){let per=Array.from({length:m},()=>new Uint8Array(D));for(let h=0;h<D;h++){let ht=tuple(h,2,m);let A=a^ht.reduce((x,y)=>x^y,0);let S=ht.map(x=>x^a),s=pack(S,2);let id=A*D+s;if(seen[id])throw Error("collision");seen[id]=1;for(let i=0;i<m;i++){let oid=A*(D/2)+pack(omit(S,i),2);if(per[i][oid])throw Error("nonuniform marginal");per[i][oid]=1;uniformCount++;if((ht[i]^a)===(ht[i]^(a^1)))throw Error("offdiagonal")}}
  if(per.some(p=>p.some(x=>x!==1)))throw Error("uniform coverage")
 }
 if(seen.some(x=>x!==1))throw Error("uniform permutation coverage");
 uniformPanels++;
}
console.log(JSON.stringify({panels,states,diag,off,comps,uniformPanels,uniformCount}));
