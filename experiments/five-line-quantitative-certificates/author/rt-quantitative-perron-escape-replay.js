const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
class Q{constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.a=a/g;this.b=b/g}add(x){return new Q(this.a*x.b+x.a*this.b,this.b*x.b)}sub(x){return new Q(this.a*x.b-x.a*this.b,this.b*x.b)}mul(x){return new Q(this.a*x.a,this.b*x.b)}div(x){return new Q(this.a*x.b,this.b*x.a)}eq(x){return this.a===x.a&&this.b===x.b}lt(x){return this.a*x.b<x.a*this.b}toString(){return this.a+'/'+this.b}}
const q=(a,b=1)=>new Q(a,b), Z=q(0),O=q(1),sum=a=>a.reduce((x,y)=>x.add(y),Z);let checks=0, panels=0,yes=0,no=0,three=0;
function ck(x){checks++;if(!x)throw Error('assertion '+checks)}

let rowsChecked=0,treeEdges=0,physicalChecks=0,selected=0,positiveBounds=0;
// Chains with all branches <= k but varying rank, saturated and deficient.
// Each source coordinate divides all incident branching entries;
// add literal unit singleton rows so the chosen x is an exact Perron vector.
for(let g=3;g<=4;g++)for(let a=1;a<=3;a++)for(let b=1;b<=3;b++)for(let c=1;c<=3;c++)for(let pattern=0;pattern<2;pattern++){
 let x=[a,b,c,...(g===4?[2]:[])], k=6, rows=[];
 for(let i=0;i<g-1;i++){let n=Array(g).fill(0);n[i]=pattern?x[i]:6;n[i+1]=pattern?6:x[i+1];rows.push(n)}
 let dot=n=>n.reduce((v,w,i)=>v+w*x[i],0),rho=Math.max(...x.map((v,i)=>rows.reduce((sum,n)=>sum+n[i]*dot(n),0)/v));
 for(let i=0;i<g;i++){let R=rows.reduce((sum,n)=>sum+n[i]*dot(n),0)/x[i]; // previous singleton rows only affect other coordinates
  ck(Number.isInteger(R));for(let z=0;z<rho-R;z++){let n=Array(g).fill(0);n[i]=1;rows.push(n)}
 }
 let S=rows.map(dot),W=S.reduce((sum,v)=>sum+v*v,0),root=-1,from=-1,to=-1,G=Z;
 for(let h=0;h<g-1&&root<0;h++)for(let j=0;j<g;j++)for(let i=0;i<g;i++)if(i!==j&&rows[h][i]&&rows[h][j]){
   let gain=q(rows[h][j]*x[i]*x[j],k).sub(q(x[j]*x[j]));if(Z.lt(gain)){root=h;from=j;to=i;G=gain;break}
 }
 if(root<0)continue;selected++;
 let adj=rows.map(()=>[]); // connect chain and each singleton to an original shared row
 for(let h=0;h<g-2;h++){adj[h].push([h+1,h+1]);adj[h+1].push([h,h+1])}
 for(let h=g-1;h<rows.length;h++){let l=rows[h].findIndex(v=>v>0),parent=Math.min(l,g-2);adj[parent].push([h,l]);adj[h].push([parent,l])}
 let parent=Array(rows.length).fill(-2),lab=Array(rows.length).fill(-1),order=[root];parent[root]=-1;
 for(let t=0;t<order.length;t++)for(let [v,l] of adj[order[t]])if(parent[v]===-2){parent[v]=order[t];lab[v]=l;order.push(v)}
 ck(order.length===rows.length);
 let sub=S.map(v=>v*v),delta=rows.map(()=>Array.from({length:g},()=>Z));delta[root][from]=q(-1);
 for(let k0=order.length-1;k0>0;k0--){let v=order[k0],u=parent[v],l=lab[v];let amount=G.mul(q(sub[v],W*x[l]*x[l]));delta[u][l]=delta[u][l].sub(amount);delta[v][l]=delta[v][l].add(amount);sub[u]+=sub[v];treeEdges++}
 ck(sub[root]===W);
 for(let i=0;i<g;i++){ck(sum(delta.map(v=>v[i])).add(i===from?O:Z).eq(Z));physicalChecks++}
 let beta=G.div(q(2*W)),t0=O.sub(q(1,rho)),eps=t0.div(beta.mul(q(2))),C=[],M=[],A=[];
 if(O.lt(eps))eps=O;
 for(let h=0;h<rows.length;h++){rowsChecked++;let n=rows[h],S0=S[h],weighted=Z;
  let minA=null,M0=Z,diag=[];
  for(let i=0;i<g;i++)if(n[i]){let a0=q(S0,rho*n[i]*x[i]),db=delta[h][i].div(q(n[i]*n[i]));diag.push([i,a0,db]);weighted=weighted.add(delta[h][i].mul(q(x[i]*x[i])));
   if(minA===null||a0.lt(minA))minA=a0;
   let abs=db.lt(Z)?Z.sub(db):db;if(M0.lt(abs))M0=abs;
   if(db.lt(Z)){let cap=a0.div(Z.sub(db).mul(q(2)));if(cap.lt(eps))eps=cap}
   ck(a0.mul(q(n[i]*x[i],S0)).eq(q(1,rho)));
  }if(h===root){weighted=weighted.add(q(n[from]*x[from]*x[to],k));let cr=q(1,k*n[to]);if(M0.lt(cr))M0=cr}
  ck(weighted.eq(G.mul(q(S0*S0,W))));
  // rational upper bound on C_h from sqrt(z)<=z+1
  let size=n.filter(z=>z>0).length,C0=q(2).div(t0).add(q(size).div(minA)).add(O.div(t0)).add(q(3));
  C.push(C0);M.push(M0);A.push(diag);if(!M0.eq(Z)){let cap=beta.div(q(2).mul(M0).mul(M0).mul(C0).mul(C0));if(cap.lt(eps))eps=cap}
 }
 ck(Z.lt(eps));ck(Z.lt(t0.sub(eps.mul(beta))));
 for(let h=0;h<rows.length;h++){for(let [i,a0,db] of A[h]){ck(Z.lt(a0.add(eps.mul(db))));physicalChecks++}
  let lower=eps.mul(beta).sub(eps.mul(eps).mul(M[h]).mul(M[h]).mul(C[h]).mul(C[h]));ck(!lower.lt(eps.mul(beta).div(q(2))));positiveBounds++}
 for(let i=0;i<g;i++)ck(sum(rows.map((n,h)=>q(n[i]*S[h],rho*x[i]))).eq(O));
}
console.log(JSON.stringify({selected,rowsChecked,treeEdges,physicalChecks,positiveBounds,checks}));
