// Independent constrained Stirling fibre search: open/close stack + exact parking.
const assert=(x,m)=>{if(!x)throw Error(m)};
function dis(w){let used=new Set();return w.map(x=>{let j=x;while(used.has(j))j++;used.add(j);return j-x})}
function stirling(w){for(let x=1;x<=w.length/2;x++){let i=w.indexOf(x),j=w.lastIndexOf(x);if(i<0||i===j||w.filter(v=>v===x).length!==2)return false;for(let k=i+1;k<j;k++)if(w[k]<=x)return false}return true}
function constrained(n,D){let states=0,depth=Array(2*n+1).fill(0),words=[],used=Array(n+1).fill(false);
 function rec(w,stack,occupied){
  states++;depth[w.length]++;if(w.length===2*n){assert(stack.length===0,'stack');words.push(w);return}
  let choices=[];if(stack.length)choices.push([stack.at(-1),false]);
  for(let x=1;x<=n;x++)if(!used[x]&&(!stack.length||x>stack.at(-1)))choices.push([x,true]);
  for(let [x,open]of choices){let j=x;while(occupied&(1n<<BigInt(j)))j++;
   if(j-x!==D[w.length])continue;let s=stack.slice();if(open){used[x]=true;s.push(x)}else s.pop();
   rec([...w,x],s,occupied|(1n<<BigInt(j)));if(open)used[x]=false;
  }
 }rec([],[],0n);return {states,depth,words}
}
function interval(w,x){return [w.indexOf(x),w.lastIndexOf(x)]}
function moveAudit(w,target){let n=w.length/2,counts=[0,0,0];let check=(u,t)=>{counts[t]++;assert(u.join(',')!==target.join(','),'adjacency type '+t)};
 for(let a=1;a<=n;a++)for(let b=a+1;b<=n;b++)check(w.map(x=>x===a?b:x===b?a:x),0);
 for(let a=1;a<=n;a++){let [i,j]=interval(w,a),block=w.slice(i,j+1),rest=w.slice(0,i).concat(w.slice(j+1));for(let k=0;k<=rest.length;k++)check(rest.slice(0,k).concat(block,rest.slice(k)),1)}
 for(let a=1;a<=n;a++)for(let b=a+1;b<=n;b++){let [i,j]=interval(w,a),[k,l]=interval(w,b);if(k<i)[i,j,k,l]=[k,l,i,j];if(j>=k)continue;check(w.slice(0,i).concat(w.slice(k,l+1),w.slice(j+1,k),w.slice(i,j+1),w.slice(l+1)),2)}
 return counts
}
const P=[1,2,2,3,5,5],Q=[2,5,5,2,1,3];
function extra(w,target){let raw=0,guard=0,occ=new Set();for(let i=0;i<w.length;i++){
 if(i+6<=w.length)for(let [a,b]of [[P,Q],[Q,P]]){let k=w[i]-a[0];if(w.slice(i,i+6).every((v,j)=>v===a[j]+k)){let v=w.slice(0,i).concat(b.map(x=>x+k),w.slice(i+6));assert(v.join()!==target.join(),'raw block connects');raw++;
 if([1,2,3,4,5,6].every(x=>!occ.has(x+k))&&stirling(v))guard++;}}
 let j=w[i];while(occ.has(j))j++;occ.add(j);
 }return [raw,guard]}
let w1=[1,2,2,3,6,6,4,5,5,4,3,1],w2=[2,6,6,2,1,3,4,5,5,4,3,1],D=[0,0,1,1,0,1,1,3,4,6,8,11],records=[];
for(let n=6;n<=12;n++){
 assert(dis(w1).join()===D.join()&&dis(w2).join()===D.join(),'target');let z=constrained(n,D),T=[w1,w2].map(w=>w.join()).sort();assert(z.words.map(w=>w.join()).sort().join('|')===T.join('|'),'fibre');
 let A=moveAudit(w1,w2),B=moveAudit(w2,w1),X=extra(w1,w2),Y=extra(w2,w1);records.push({n,depth:z.depth,states:z.states,moves:A.map((x,i)=>x+B[i]),blocks:X.map((x,i)=>x+Y[i])});
 w1=[1,...w1.map(x=>x+1),1];w2=[1,...w2.map(x=>x+1),1];D=[0,...D,2*n+1]
}
console.log(JSON.stringify(records));