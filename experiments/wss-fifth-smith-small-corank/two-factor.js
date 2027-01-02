// Exact independent controls for the two-factor theorem: homogeneous Hankel annihilators and literal high profiles.
function mod(x,p){return (x%p+p)%p}
function rank(A,p){A=A.map(r=>r.map(v=>mod(v,p)));let r=0;for(let j=0;j<A[0].length&&r<A.length;j++){let k=A.findIndex((x,i)=>i>=r&&x[j]!==0);if(k<0)continue;[A[r],A[k]]=[A[k],A[r]];let u=1;while((u*A[r][j])%p!==1)u++;A[r]=A[r].map(x=>x*u%p);for(let i=r+1;i<A.length;i++){let v=A[i][j];A[i]=A[i].map((x,l)=>mod(x-v*A[r][l],p))}r++}return r}
let seqs=0,deficient=0,ann=0;
for(let d=1;d<=4;d++){let N=2*d-2,p=3;for(let code=0;code<p**(N+1);code++){let m=[],z=code;for(let i=0;i<=N;i++){m.push(z%p);z=Math.floor(z/p)}let R=rank(Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>m[i+j])),p);seqs++;if(R<d){deficient++;let cat=Array.from({length:N-R+1},(_,j)=>Array.from({length:R+1},(_,i)=>m[i+j]));if(rank(cat,p)>=R+1)throw Error('annihilator');ann++}}}
const S=2400,Q=1000*S,dist=(x,e)=>Math.min(...Array.from({length:170},(_,i)=>Math.abs(x-(2*i+e)*Q)));
function signature(r,t){ // integer scale S; r+0 at exact equality for E only
 let E=(Q-t*1000)<Math.min(Q/5,dist(r*1000+1,0),dist(2*(r*1000+1),1)),g=5*t<4*S,rows=[];
 for(let j=-83;j<=82;j++){let x=Math.abs(j*S+t);if(x>(j%2? r:2*r))continue;let poles=[];for(let [d,h] of [[3,2],[5,4]])for(let l=1;l*S<d*x;l++)if(mod(l-d*j-h,2*d)===0||mod(l-d*j+h,2*d)===0)poles.push([d,l]);rows.push([j,Math.sign(j*S+t),poles])}
 return JSON.stringify([E,g,rows])
}
let panels=0,changes=0,equalities=0,max=0;
for(let k=0;k<=20;k++)for(let cuts of [[S/4,S/3,2*S/5,S/2],[3*S/2,8*S/5,5*S/3,7*S/4]])for(let i=0;i<cuts.length-1;i++){
 let s=(cuts[i]+cuts[i+1])/2,r=2*k*S+s;if(r<S||r>41*S)continue;
 let u=s<S/2?(s<S/3?S-s:2*s):(s<5*S/3?4*S-2*s:s-S);
 if(!(2*S/3<u&&u<S))throw Error('membership threshold');
 let ts=[2*S/3,u,4*S/5,S].sort((a,b)=>a-b);if(new Set(ts).size!==4)throw Error('unexpected threshold equality');
 let vals=[];for(let j=0;j<ts.length-1;j++){vals.push(signature(r,(ts[j]+ts[j+1])/2));if(j<ts.length-2&&ts[j+1]===u){let at=signature(r,u),right=signature(r,(ts[j+1]+ts[j+2])/2);if(at!==vals.at(-1)&&at!==right)throw Error('literal equality');equalities++;vals.push(at)}}
 let c=vals.slice(1).filter((v,i)=>v!==vals[i]).length;if(c>2)throw Error('more than two high transitions');changes+=c;max=Math.max(max,c);panels++;
}
if(panels!==120)throw Error('profile coverage '+panels);
console.log('PASS', {seqs,deficient,ann,panels,changes,equalities,max});
