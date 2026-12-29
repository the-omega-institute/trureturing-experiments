// Exact relative cyclic bandwidth and primitive comparison-fibre replay.
// Independent literal primitive masks vs quotient frontier DP with global content.
// Run: node experiments/relative-cyclic-width/replay.js
// Expected: {"graphPanels":546,"literalWords":8828,"sigChecks":8736,"zeroCounts":5624,"quotientPanels":10771,"frontierChecks":47501,"maxFrontier":4,"states":203272,"transitions":565045,"large":777,"fullBand":21,"collapse":3}
// Standard frontier DP; distinct all-period width certificate. Finite mathematical replay.
// Independent exact relative cyclic-bandwidth primitive fibre replay.
const assert=(x,m)=>{if(!x)throw Error(m)},mod=(x,n)=>(x%n+n)%n;
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
function mu(x){let s=1;for(let p=2;p*p<=x;p++)if(x%p===0){x/=p;if(x%p===0)return 0;s=-s}return x>1?-s:s}
function inv(a,n){if(n===1)return 0;for(let i=0;i<n;i++)if(a*i%n===1)return i;throw Error('not unit')}
function parts(n,k,cb,a=[]){if(k===1){if(n>0)cb([...a,n]);return}for(let j=1;j<=n-k+1;j++)parts(n-j,k-1,cb,[...a,j])}
function words(F,cb,a=[]){if(F.every(x=>x===0)){cb(a);return}for(let i=0;i<F.length;i++)if(F[i]){F[i]--;words(F,cb,[...a,i]);F[i]++}}
function primitive(w){for(let s=1;s<w.length;s++)if(w.every((v,i)=>v===w[(i+s)%w.length]))return false;return true}
let quotientPanels=0,maxFrontier=0,frontierChecks=0,states=0,transitions=0;
function dp(F,d,g,v,w,E,signature){
 const gp=gcd(g,d),n=d/gp,mu=inv(g/gp,n)*v%n,ell=F.length;
 function position(x){x=mod(x,d);let a=x%gp,k=(x-a)/gp;return a*n+mod(mu*k,n)}
 let check=Array.from({length:d},()=>[]),last=Array.from({length:d},(_,i)=>i);
 let contrad=false;
 E.forEach(([a,b],j)=>{let x=position(a),y=position(b),same=(signature>>j&1)!==0;if(x>y)[x,y]=[y,x];assert(Math.floor(x/n)===Math.floor(y/n),'cosets');let delta=y-x;assert(Math.min(delta,n-delta)<=w,'relative width');
 if(x===y){if(!same)contrad=true;return}check[y].push([x,same]);last[x]=Math.max(last[x],y)});
 quotientPanels++;
 if(contrad)return 0n;
 let D=new Map([[Array(ell-1).fill(0).join(',')+'|',1n]]),active=[];
 for(let i=0;i<d;i++){
  let next=active.filter(j=>last[j]>i);if(last[i]>i)next.push(i);
  assert(next.length<=2*w,'frontier');maxFrontier=Math.max(maxFrontier,next.length);frontierChecks++;
  let N=new Map();
  for(let [key,num] of D){
   states++;let [cnt,col]=key.split('|'),counts=cnt.split(',').map(Number),colors=col?col.split(',').map(Number):[];
   let assignedLast=i-counts.reduce((a,b)=>a+b,0);
   for(let a=0;a<ell;a++){
    transitions++;if(a<ell-1?counts[a]>=F[a]:assignedLast>=F[a])continue;
    if(!check[i].every(([j,same])=>(colors[active.indexOf(j)]===a)===same))continue;
    let C=counts.slice();if(a<ell-1)C[a]++;
    let Y=next.map(j=>j===i?a:colors[active.indexOf(j)]);
    let k=C.join(',')+'|'+Y.join(',');N.set(k,(N.get(k)||0n)+num)
   }
  }
  D=N;active=next
 }
 return D.get(F.slice(0,-1).join(',')+'|')||0n
}
function total(F,g,v,w,E,S){let q=F.reduce((a,b)=>a+b),h=F.reduce(gcd),z=0n;for(let r=1;r<=h;r++)if(h%r===0&&mu(r))z+=BigInt(mu(r))*dp(F.map(x=>x/r),q/r,g,v,w,E,S);return z}
let seed=7891;function rnd(n){seed=(1664525*seed+1013904223)>>>0;return seed%n}
let graphPanels=0,literalWords=0,sigChecks=0,zeroCounts=0;
for(let q=2;q<=8;q++)for(let ell=2;ell<=Math.min(3,q);ell++)parts(q,ell,F=>{
 const configs=[];for(let g=1;g<=q;g++)if(q%g===0){let n=q/g;let units=n===1?[0]:Array.from({length:n},(_,i)=>i).filter(v=>gcd(v,n)===1);
 for(let v of units){let w=Math.min(2,Math.floor(n/2));let E=[];for(let j=0;j<4;j++){let x=rnd(q),step=mod((rnd(2*w+1)-w)*inv(v,n),n);E.push([x,(x+g*step)%q])}configs.push({g,v,w,E})}}
 const hist=configs.map(()=>Array(16).fill(0n));
 words(F.slice(),w=>{literalWords++;if(!primitive(w))return;configs.forEach(({E},i)=>{let m=0;E.forEach(([a,b],j)=>{if(w[a]===w[b])m|=1<<j});hist[i][m]++})});
 configs.forEach(({g,v,w,E},i)=>{graphPanels++;for(let m=0;m<16;m++){let a=total(F,g,v,w,E,m);assert(a===hist[i][m],'literal signature count');sigChecks++;if(a===0n)zeroCounts++}})
});
// Larger whole single-shift observations, independent closed cycle count for binary alternating.
let large=0;
for(let q=4;q<=80;q+=2)for(let g=1;g<=q;g++)if(q%g===0){let n=q/g;if(n%2)continue;
 let E=Array.from({length:q},(_,i)=>[i,(i+g)%q]);
 // all edges inequality, directly apply one period slice: each even orbit has 2 alternating colorings with equal counts.
 for(let r=1;r<=q/2;r++)if((q/2)%r===0){let d=q/r,gp=gcd(g,d),np=d/gp,F=[d/2,d/2];
   let got=dp(F,d,g,1,1,E,0),want=np%2===0?2n**BigInt(gp):0n;assert(got===want,'large alternating');large++
 }
}
let fullBand=0,collapse=0;
for(let q=6;q<=12;q++){
 let E=[];for(let i=0;i<q;i++)for(let k=1;k<=2;k++)E.push([i,(i+k)%q]);
 for(let t=0;t<3;t++){let w=Array.from({length:q},()=>rnd(2)),a=w.filter(x=>x===0).length;if(a===0||a===q)continue;
 let F=[a,q-a],S=0;E.forEach(([i,j],k)=>{if(w[i]===w[j])S|=1<<k});
 let cnt=0n;words(F.slice(),x=>{if(primitive(x)&&E.every(([i,j],k)=>(x[i]===x[j])===Boolean(S>>k&1)))cnt++});
 assert(total(F,1,1,2,E,S)===cnt,'full ring bandwidth');fullBand++;
 }
}
assert(dp([1,2],3,2,1,1,[[0,2],[3,5]],1)===0n,'contradictory projected duplicate');collapse++;
assert(dp([1,2],3,3,1,1,[[0,3]],0)===0n,'collapsed difference loop');collapse++;
assert(dp([1,2],3,3,1,1,[[0,3]],1)===3n,'collapsed equality loop');collapse++;
console.log(JSON.stringify({graphPanels,literalWords,sigChecks,zeroCounts,quotientPanels,frontierChecks,maxFrontier,states,transitions,large,fullBand,collapse}));
