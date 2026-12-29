// Exact replay for normalized literal binary rotation witness counts.
// Prior all-content optimum: source-theories #1594 and experiments #4194.
// Research #486 supplied the three-return table; #487 supplied the sharp
// cutoff, both credited to Codex Research session 01a2705a. This new check
// concerns witness COUNT and faster compressed coefficient evaluation.
// Run from repo root: node experiments/binary-rotation-witness-count/replay.js
// Expected: {"panels":9687,"coeffs":117122,"literalPanels":200,"literalColorings":3032,"reconstructed":2500,"contents":2500,"maskPanels":84,"maskWords":380628}
// Exact literal count comparison and compressed three-type coefficient reconstruction.
const assert=(p,m)=>{if(!p)throw Error(m)};
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
function prime(a){if(a<2)return false;for(let d=2;d*d<=a;d++)if(a%d===0)return false;return true}
const B=[[1n]];for(let n=1;n<=40;n++){let t=B[n-1];B.push(Array.from({length:n+1},(_,i)=>(t[i-1]||0n)+(t[i]||0n)))}
function panel(q,m,s){
 const g=gcd(q,s),paths=[],labels=Array(q).fill(-1);
 for(let i=0;i<m;i++){
  let p=[],j=i;do{j=(j+s)%q;assert(labels[j]<0,'duplicate');labels[j]=i;p.push(j)}while(j>=m);
  paths.push(p)
 }
 assert(labels.every(x=>x>=0),'cover');
 let x=paths[0].length,y=paths[m-1].length,a=paths[0].at(-1),b=m-1-paths[m-1].at(-1);
 let X=m-a,Y=m-b,Z=a+b-m;
 assert(X>0&&Y>0&&Z>=0&&X+Y+Z===m,'type counts');
 let types=paths.map((p,i)=>i<X?0:i<X+Z?2:1),w=[x,y,x+y],mult=[X,Y,Z];
 assert(paths.every((p,i)=>p.length===w[types[i]]),'first return');
 return {q,m,s,g,paths,types,w,mult}
}
function compact(w,mult,A,witness=false){
 let [x,y]=w,[X,Y,Z]=mult,ans=0n;
 for(let u=0;u<=X+Z;u++){
  let t=A-u*x;if(t<0||t%y!==0)continue;let v=t/y;
  for(let c=Math.max(0,u-X,v-Y);c<=Math.min(Z,u,v);c++){
   if(witness)return [u-c,v-c,c];
   ans+=B[X][u-c]*B[Y][v-c]*B[Z][c]
  }
 }return witness?null:ans
}
function dp(P){
 let c=Array(P.q+1).fill(0n);c[0]=1n;
 for(let p of P.paths)for(let a=P.q;a>=p.length;a--)c[a]+=c[a-p.length];
 return c
}
function mono(P,A){let n=P.q/P.g;return A%n===0?B[P.g][A/n]:0n}
function literal(P){
 let C=Array(P.q+1).fill(0n),n=0;
 for(let bits=0;bits<2**P.m;bits++){
  let a=0,orb=Array(P.g).fill(0);
  for(let i=0;i<P.m;i++){let v=(bits>>i&1)?1:2;orb[i%P.g]|=v;if(v===1)a+=P.paths[i].length}
  if(orb.includes(3)){C[a]++;n++}
 }return [C,n]
}
function reconstruct(P,A){
 for(let i=0;i<P.m;i++)for(let j=0;j<P.m;j++)if(i!==j&&i%P.g===j%P.g){
  let mult=P.mult.slice();mult[P.types[i]]--;mult[P.types[j]]--;
  let c=compact(P.w,mult,A-P.paths[i].length,true);if(!c)continue;
  let w=Array(P.q).fill(1);for(let k=0;k<P.m;k++){
   if(k===i||k!==j&&c[P.types[k]]>0){if(k!==i)c[P.types[k]]--;for(let v of P.paths[k])w[v]=0}
  }assert(c.every(x=>x===0),'quota');return w
 }return null
}
function gap(w){let q=w.length,max=0;for(let s=1;s<=q/2;s++){let run=0,mis=false;for(let i=0;i<2*q;i++){if(w[i%q]===w[(i+s)%q]){run++;max=Math.max(max,run)}else{run=0;mis=true}}if(!mis)return -1}return max}
let panels=0,coeffs=0,literalPanels=0,literalColorings=0,reconstructed=0,contents=0,maskPanels=0,maskWords=0;
function masks(P){let C=Array(P.q+1).fill(0n),full=(1<<P.q)-1,cut=(1<<P.m)-1;for(let w=1;w<full;w++){maskWords++;let rot=((w>>P.s)|(w<<(P.q-P.s)))&full,d=w^rot;if(!d||(d&~cut))continue;let z=w,n=0;while(z){z&=z-1;n++}let h=gcd(n,P.q-n);if(P.m>2+Math.min(h-1,P.q/h))continue;for(let s=1;s<P.q;s++)assert(w!==(((w>>s)|(w<<(P.q-s)))&full),'imprimitive literal');C[n]++}maskPanels++;return C}
for(let q=2;q<=100;q++){
 let max=Math.max(...Array.from({length:Math.floor(q/2)},(_,a)=>{let h=gcd(a+1,q-a-1);return 2+Math.min(h-1,q/h)}));
 let best=Array(Math.floor(q/2)+1).fill(Infinity);
 for(let m=2;m<=max;m++)for(let s=1;s<=q/2;s++)if(gcd(q,s)<m){
  let P=panel(q,m,s),D=dp(P),L=q<=20?literal(P):null,J=q<=14?masks(P):null;panels++;
  if(L){literalPanels++;literalColorings+=2**m}
  for(let A=1;A<=q/2;A++){
   let h=gcd(A,q-A),M=2+Math.min(h-1,q/h);if(m>M)continue;
   let C=compact(P.w,P.mult,A)-mono(P,A);assert(C===D[A]-mono(P,A),'coefficient');coeffs++;
   if(L)assert(C===L[0][A],'literal path count');if(J)assert(C===J[A],'literal normalized word count');
   if(C>0n&&best[A]===Infinity){let w=reconstruct(P,A);assert(w&&w.filter(x=>x===0).length===A,'witness content');
     assert(w.slice(m).every((x,i)=>x===w[(i+m+s)%q]),'literal tail');
     assert(w.some((x,i)=>x!==w[(i+s)%q]),'mismatch');
     assert(gap(w)>=q-m,'primitive');best[A]=m-2;reconstructed++;
   }
  }
 }
 for(let A=1;A<=q/2;A++){let B=q-A,h=gcd(A,B),T=best[A];assert(T<=Math.min(h-1,q/h),'bound');assert(T*(T+1)<=q,'quadratic');
  if(prime(A)&&B%A===0)assert(T===Math.min(A-1,B/A+1),'prime');
  assert((T*(T+1)===q)===(prime(A)&&A>=3&&B===A*(A-2)),'equality');contents++;
 }
}
console.log(JSON.stringify({panels,coeffs,literalPanels,literalColorings,reconstructed,contents,maskPanels,maskWords}));
