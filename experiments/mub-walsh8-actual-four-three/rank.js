const ck=(x,m)=>{if(!x)throw Error(m||"assert")};
const parity=x=>{let y=0;while(x){x&=x-1;y^=1;}return y},dot=(x,y)=>parity(x&y);
const f=[0,1,3,6,7,4,5,2],B=(a,b)=>f[a]^f[b]^f[a^b];
function E(i,a,x){let q=x>>(3*i)&7,S=0;for(let h=0;h<i;h++)S^=x>>(3*h)&7;return[x^(a<<(3*i)),dot(f[a],q)^dot(S,f[q]^f[q^a])];}
let cross=0;
for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let x=0;x<512;x++){
 let [u,p]=E(j,b,x),[v,q]=E(i,a,u),[w,r]=E(i,a,x),[z,s]=E(j,b,w);
 ck(v===z&&(p^q^r^s)===(dot(a,f[b])^dot(B(a,b),x>>(3*j)&7)),"n8 cross character");cross++;
}
ck(B(1,2)===4&&B(1,4)===2&&B(2,4)===1,"all frequencies");
const f4=[0,1,3,2],F=(a,b)=>dot(a,f4[b]),Ft=(a,b)=>F(b,a),H=(a,b)=>F(a,b)^Ft(a,b);
const M=x=>((x&1)^((x>>1)&1))|((x&1)<<1);
let ranklog=[];
for(let m=1;m<=40;m++){
 const rows=[];
 for(let i=0;i<m;i++)for(let a of [1,2]){
  let r=0n;
  for(let j=0;j<m;j++)for(let [b,k]of [[1,0],[2,1]]){
   let c=i<j?F(a,b):i>j?Ft(a,b):H(a,b);
   if(c)r|=1n<<BigInt(2*j+k);
  }rows.push(r);
 }
 let piv=new Map();for(let r of rows)while(r){let k=r.toString(2).length-1;if(piv.has(k))r^=piv.get(k);else{piv.set(k,r);break;}}
 let dim=2*m-piv.size,expected=m%3===2?2:0;ck(dim===expected,"rank");
 let solutions=0;
 for(let S=0;S<4;S++){
  let p=0,v=[];
  for(let i=0;i<m;i++){let z=M(p^S);v.push(z^p);p=z;}
  if(p!==S)continue;
  let bit=0n;for(let i=0;i<m;i++)bit|=BigInt(v[i])<<BigInt(2*i);
  for(let r of rows){let a=r&bit,s=0;while(a){a&=a-1n;s^=1;}ck(s===0,"prefix radical");}
  solutions++;
 }
 ck(solutions===1<<expected,"radical size");ranklog.push([m,piv.size]);
}
console.log("PASS",cross,"n8 literal cross-character panels, all three frequencies; n4 rank prefix checks",JSON.stringify(ranklog));
