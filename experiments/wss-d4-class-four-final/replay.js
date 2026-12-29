const assert=x=>{if(!x)throw Error("assert")},mod=(x,n)=>((x%n)+n)%n,eq=(a,b)=>a.every((v,i)=>v===b[i]),b2=n=>n*(n-1)/2,b3=n=>n*(n-1)*(n-2)/6;
function pow(a,b,n){let r=1n;for(;b;b>>=1n,a=a*a%n)if(b&1n)r=r*a%n;return r}
let Xgroups=0,Ygroups=0,assoc=0,relations=0,tame=0,variation=0,Vorbit=0,counts=0;
function run(p,m,mul,gens,chain,par){let id=[0,0,0,0,0];let {X,Y,C,U,Z}=gens;
 const gp=(g,n)=>{let z=id;for(;n;n=Math.floor(n/2),g=mul(g,g))if(n%2)z=mul(z,g);return z},comm=(a,b)=>mul(mul(a,b),mul(gp(a,p**4-1),gp(b,p**4-1)));
 assert(eq(comm(X,Y),C)&&eq(gp(U,p),id)&&eq(gp(Z,p),id));relations+=3;
 if(chain==='X'){let {V,w}=par;assert(eq(comm(X,C),U)&&eq(comm(X,U),Z)&&eq(comm(Y,C),id)&&eq(gp(X,m),id)&&eq(gp(C,p),gp(Z,V))&&eq(gp(Y,p),mul(gp(U,V),gp(Z,w))));relations+=6;}
 else{let {A,S,W,t}=par;assert(eq(comm(Y,C),U)&&eq(comm(Y,U),Z)&&eq(comm(X,U),id)&&eq(comm(X,C),gp(Z,A))&&eq(gp(C,p),gp(Z,mod(-b3(p),p)))&&eq(gp(Y,p),gp(Z,S))&&eq(gp(X,m),mul(gp(U,W),gp(Z,t))));relations+=7;}
 let pts=[id,X,Y,C,U,Z,[p-1,p-1,p-1,p-1,m-1]];for(let i=0;i<18;i++)pts.push([mod(i*i,p),mod(i*7+1,p),mod(i+3,p),mod(i*i+1,p),mod(i*17+i*i,m)]);
 for(let i=0;i<pts.length;i++)for(let j=0;j<pts.length;j++){let a=pts[i],b=pts[j],c=pts[(i*3+j*11)%pts.length];assert(eq(mul(mul(a,b),c),mul(a,mul(b,c))));assoc++}
 for(let rr=1;rr<p;rr++){let r=Number(pow(BigInt(rr),BigInt(p),BigInt(p*p))),Y1=gp(Y,r),C1=comm(X,Y1),U1=chain==='X'?comm(X,C1):comm(Y1,C1),Z1=chain==='X'?comm(X,U1):comm(Y1,U1);
  const act=g=>{let B=chain==='X'?[Y1,C1,U1,Z1,X]:[C1,U1,Z1,Y1,X];return B.reduce((acc,h,i)=>mul(acc,gp(h,g[i])),id)};
  for(let i=0;i<pts.length;i++)for(let j=0;j<pts.length;j+=5){assert(eq(act(mul(pts[i],pts[j])),mul(act(pts[i]),act(pts[j]))));tame++}
 }
}
for(let p of [3,7,11])for(let Aexp of [1,2]){let m=p**Aexp;
 for(let V=0;V<p;V++){if(Aexp===1&&mod(V+b3(p),p)!==0)continue;
  const make=w=>{const norm=(j,l,h,t,i)=>{let qj=Math.floor(j/p);j=mod(j,p);h+=V*qj;t+=w*qj;let ql=Math.floor(l/p);l=mod(l,p);t+=V*ql;return [j,l,mod(h,p),mod(t,p),mod(i,m)]};return(g,s)=>{let[j,l,h,t,i]=g,[J,L,H,T,I]=s;return norm(j+J,l+L+i*J,h+H+b2(i)*J+i*L,t+T+b3(i)*J+b2(i)*L+i*H,i+I)}};
  let base=make(0);for(let w=0;w<p;w+=Math.max(1,p-1)){Xgroups++;let mul=make(w);run(p,m,mul,{X:[0,0,0,0,1],Y:[1,0,0,0,0],C:[0,1,0,0,0],U:[0,0,1,0,0],Z:[0,0,0,1,0]},'X',{V,w});
   for(let i=0;i<20;i++){let a=[mod(i,p),mod(i*3,p),mod(i+1,p),0,mod(i*7,m)],b=[p-1,mod(i+2,p),0,0,mod(i*11,m)],g=mul(a,b),h=base(a,b);assert(g.slice(0,3).every((x,k)=>x===h[k])&&g[4]===h[4]&&mod(g[3]-h[3],p)===mod(w*Math.floor((a[0]+b[0])/p),p));variation++}
  }
 }
 let W=mod(b3(p)*(m/p),p),t=mod(-W,p);
 for(let A=0;A<(p===3?p:1);A++){
  const make=S=>{let B=b3(p);const norm=(l,h,z,j)=>{let ql=Math.floor(l/p),qj=Math.floor(j/p);return [mod(l,p),mod(h,p),mod(z-B*ql+S*qj,p),mod(j,p)]};const N=(g,s)=>{let[l,h,z,j]=g,[L,H,Z,J]=s;return norm(l+L,h+H+j*L,z+Z+b2(j)*L+j*H,j+J)};
   return(g,s)=>{let[l,h,z,j,i]=g,[L,H,Z,J,I]=s;let B2=norm(L+i*J,H+i*b2(J),Z+i*A*L+A*b2(i)*J+i*b3(J),J);
    let r=N([l,h,z,j],B2),carry=Math.floor((i+I)/m);r=N(r,[0,W*carry,t*carry,0]);return [...r,mod(i+I,m)];};};
  let base=make(0);for(let S=0;S<(p===3?p:1);S++){Ygroups++;let mul=make(S);run(p,m,mul,{X:[0,0,0,0,1],Y:[0,0,0,1,0],C:[1,0,0,0,0],U:[0,1,0,0,0],Z:[0,0,1,0,0]},'Y',{A,S,W,t});
   for(let i=0;i<20;i++){let a=[mod(i,p),mod(i*3,p),0,mod(i+1,p),mod(i*7,m)],b=[p-1,mod(i+2,p),0,p-1,mod(i*11,m)],g=mul(a,b),h=base(a,b);assert(g[0]===h[0]&&g[1]===h[1]&&g[3]===h[3]&&g[4]===h[4]&&mod(g[2]-h[2],p)===mod(S*Math.floor((a[3]+b[3])/p),p));variation++}
  }
 }
 for(let b=1;b<p;b++){let vals=new Set;for(let t=0;t<p;t++){let v=Array.from({length:p},(_,v)=>v).find(v=>mod(v*b-t,p)===0);vals.add(v);}assert(vals.size===p);Vorbit++;}
 for(let a=2;a<=5;a++){let e2=p**(Math.min(a-1,2)+1),cyclic=a>=4?p**3*(p-2):0,cls3=p===3?p**4:p**3,Xcount=a===2?p**2:p**3,Ycount=p===3?p**4:p**3,total=e2+cyclic+cls3+Xcount+Ycount;
  assert(total===(p===3?(a===2?2*p*p+2*p**4:a===3?2*p**3+2*p**4:3*p**4):(a===2?2*p*p+2*p**3:a===3?4*p**3:p**3*(p+2))));counts++}
}
console.log(JSON.stringify({Xgroups,Ygroups,assoc,relations,tame,variation,Vorbit,counts}));
