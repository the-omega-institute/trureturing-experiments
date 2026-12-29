const assert=x=>{if(!x)throw Error("assert")};let separator=0,floors=0,words=0,intervals=0,negative=0;
for(let a=1;a<=8;a++)for(let b=1;b<=8;b++)for(let c=0;c<=8;c++)for(let x=-12;x<=12;x++)for(let y=-12;y<=12;y++){
 if(!x&&!y)continue;let p=a*x,q=b*x+c*y;
 if(p>0&&q<0){assert(c>0&&y<0);separator++;}
 if(p===0&&q===0){assert(c===0);floors++;}
}
function check(w){let pos=[0,1,2,3].map(s=>w.flatMap((x,i)=>x===s?[i]:[]));let f=[0,1,2,3].sort((a,b)=>pos[a][0]-pos[b][0]);let sig=f.every((x,i)=>x===(f[0]+i)%4)?1:f.every((x,i)=>x===(f[0]+4-i)%4)?-1:0;if(!sig)return;words++;
 for(let s=0;s<4;s++)for(let j=1;j<pos[s].length;j++){let a=pos[s][j-1],b=pos[s][j];let p=pos[(s+1)%4].filter(v=>a<v&&v<b),q=pos[(s+3)%4].filter(v=>a<v&&v<b);assert(p.length===1&&q.length===1&&sig*(q[0]-p[0])>0);intervals++;}
}
function dfs(w,c,last){if(c.every(x=>x>=1)){check(w);check([...w].reverse())}if(w.length>=16)return;
 for(let s=0;s<4;s++){if(c[s]>=5)continue;let L=last.slice(),ok=true;for(let t=0;t<4;t++)if((s+t)%2===1){let k=Math.min(s,t)*4+Math.max(s,t);if(last[k]===s)ok=false;L[k]=s;}if(!ok)continue;c[s]++;w.push(s);dfs(w,c,L);w.pop();c[s]--;}}
dfs([],Array(4).fill(0),Array(16).fill(-1));
for(let d=32;d<=128;d+=8){const h=d/2,q=d/4,e=d/8;const sep=(a,b)=>Math.min(Math.abs(a-b),d-Math.abs(a-b));for(let x=h-e;x<=h;x++){let A=[];for(let s=0;s<d;s++)if(sep(s,0)>q&&sep(s,x)>q)A.push(s);for(let a of A)for(let b of A){assert(sep(a,b)<=h-x);assert(sep(a,b)<h-e);negative++;}}}
console.log(JSON.stringify({separator,floors,words,intervals,negative}));
