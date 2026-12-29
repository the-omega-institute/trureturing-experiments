const assert=(b,m)=>{if(!b)throw Error(m)};
function dis(w){let o=new Set();return w.map(x=>{let s=x;while(o.has(s))s++;o.add(s);return s-x})}
function words(n,cb,w=[]){if(w.length===2*n){cb(w);return}let x=w.length/2+1;for(let j=0;j<=w.length;j++)words(n,cb,w.slice(0,j).concat(x,x,w.slice(j)))}
const P=[1,2,2,3,5,5],Q=[2,5,5,2,1,3];
function stirling(w){for(let a=1;a<=w.length/2;a++){let i=w.indexOf(a),j=w.lastIndexOf(a);if(i<0||i===j||w.filter(x=>x===a).length!==2)return false;for(let k=i+1;k<j;k++)if(w[k]<=a)return false}return true}
function raw(w,cb){let n=w.length/2;
 for(let a=1;a<=n;a++)for(let b=a+1;b<=n;b++)cb(w.map(x=>x===a?b:x===b?a:x),0);
 for(let a=1;a<=n;a++){let i=w.indexOf(a),j=w.lastIndexOf(a),l=w.slice(i,j+1),r=w.slice(0,i).concat(w.slice(j+1));for(let k=0;k<=r.length;k++)cb(r.slice(0,k).concat(l,r.slice(k)),1)}
 for(let a=1;a<=n;a++)for(let b=a+1;b<=n;b++){let i=w.indexOf(a),j=w.lastIndexOf(a),k=w.indexOf(b),l=w.lastIndexOf(b);if(i>k)[i,j,k,l]=[k,l,i,j];if(j<k)cb(w.slice(0,i).concat(w.slice(k,l+1),w.slice(j+1,k),w.slice(i,j+1),w.slice(l+1)),2)}
 let occupied=new Set();
 for(let i=0;i<w.length;i++){
  if(i+6<=w.length)for(let [a,b]of [[P,Q],[Q,P]]){
   let offset=w[i]-a[0];if(w.slice(i,i+6).every((x,j)=>x===a[j]+offset)&&[1,2,3,4,5,6].every(x=>!occupied.has(x+offset))){
    let v=w.slice(0,i).concat(b.map(x=>x+offset),w.slice(i+6));if(stirling(v))cb(v,3)
   }
  }
  let x=w[i];while(occupied.has(x))x++;occupied.add(x)
 }
}
function noLate(D){let z=0;for(let i=D.length-1;i>=0;i--){if(D[i]===0)z++;else if(z>=2)return false}return true}
let result=[];
for(let n=5;n<=7;n++){
 let f=new Map(),num=0;words(n,w=>{let key=dis(w).join(',');if(!f.has(key))f.set(key,[]);f.get(key).push(w);num++});
 let disconnected=0,pairs=0,good=[];
 for(let [k,F]of f){if(F.length<2)continue;
  let I=new Map(F.map((w,i)=>[w.join(','),i])),p=F.map((_,i)=>i);function rt(i){while(p[i]!==i)i=p[i];return i}
  F.forEach((w,i)=>raw(w,v=>{let j=I.get(v.join(','));if(j!==undefined)p[rt(i)]=rt(j)}));
  let cc=new Set(p.map((_,i)=>rt(i))).size;if(cc>1){disconnected++;if(F.length===2){pairs++;let D=k.split(',').map(Number);if(D.at(-1)===2*n-1&&noLate(D))good.push({D,F})}}
 }
 result.push({n,num,fibres:f.size,disconnected,pairs,good:good.slice(0,5),goodN:good.length})
}
console.log(JSON.stringify(result));