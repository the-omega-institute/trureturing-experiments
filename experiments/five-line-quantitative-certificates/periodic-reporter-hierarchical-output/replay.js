// Exact hierarchical corruption ball and literal periodic-reporter replay; Node.js, no dependencies.
const assert=(x,msg='assert')=>{if(!x)throw Error(msg)};
const prod=(L)=>L.reduce((a,b)=>a.flatMap(x=>b.map(y=>[...x,y])),[[]]);
const words=(n,alphabet='01')=>prod(Array(n).fill([...alphabet])).map(x=>x.join(''));
const choose=(n,k)=>{
  let out=[];
  function rec(i,L){if(L.length===k){out.push(L);return}for(let j=i;j<=n-(k-L.length);j++)rec(j+1,[...L,j]);}
  rec(0,[]);return out;
};
const dist=(a,b)=>[...a].reduce((s,x,i)=>s+Number(x!==b[i]),0);
function metric(ds,T,L){
 let u=ds.map(d=>Math.max(0,d-L)).sort((a,b)=>a-b);
 return u.slice(0,Math.max(0,u.length-T)).reduce((a,b)=>a+b,0);
}
function canObserve(C,O,B){
 let [ET,ST,ES,SS,EL,SL]=B;
 let keep=[],slotErase=0;
 for(let i=0;i<C.length;i++){
  if(O[i]==='*')continue;
  let er=0,err=0;
  for(let j=0;j<C[i].length;j++){
   if(O[i][j]==='?')er++;
   else if(O[i][j]!==C[i][j])err++;
  }
  slotErase+=Math.max(0,er-SL);
  keep.push(err);
 }
 if(C.length-keep.length>ST||slotErase>SS)return false;
 // Independently enumerate the selected transcript substitutions rather
 // than use the sorted distance criterion about pairs.
 for(let k=0;k<=Math.min(ET,keep.length);k++)for(let replace of choose(keep.length,k)){
  let set=new Set(replace);
  let err=keep.reduce((a,v,j)=>a+(set.has(j)?0:Math.max(0,v-EL)),0);
  if(err<=ES)return true;
 }
 return false;
}
// On small suites, independently generate literal operations with separate
// local and global charge counters, and compare against canObserve.
function operationBall(C,B){
 let [ET,ST,ES,SS,EL,SL]=B;
 let final=new Set();
 function stage1(i,out,e,s){
  if(i===C.length){
   function slot(i,j,prefix,current,eG,sG,eL,sL){
    if(i===out.length){final.add(JSON.stringify(prefix));return;}
    if(out[i]==='*'){slot(i+1,0,[...prefix,'*'],'',eG,sG,0,0);return}
    if(j===out[i].length){slot(i+1,0,[...prefix,current],'',eG,sG,0,0);return}
    let x=out[i][j],flip=x==='0'?'1':'0';
    slot(i,j+1,prefix,current+x,eG,sG,eL,sL);
    if(eG<ES)slot(i,j+1,prefix,current+flip,eG+1,sG,eL,sL);
    if(eL<EL)slot(i,j+1,prefix,current+flip,eG,sG,eL+1,sL);
    if(sG<SS)slot(i,j+1,prefix,current+'?',eG,sG+1,eL,sL);
    if(sL<SL)slot(i,j+1,prefix,current+'?',eG,sG,eL,sL+1);
   }
   slot(0,0,[],'',0,0,0,0);
   return;
  }
  stage1(i+1,[...out,C[i]],e,s);
  if(s<ST)stage1(i+1,[...out,'*'],e,s+1);
  if(e<ET)for(let w of words(C[i].length))if(w!==C[i])stage1(i+1,[...out,w],e+1,s);
 }
 stage1(0,[],0,0);return final;
}
let ballPanels=0,ballPairs=0,observations=0,operational=0;
let lengths=[[0],[1],[1,1],[0,1,2],[1,1,1],[2,2],[1,1,1,1],[1,2,2],[2,2,2]];
let smallBudgets=prod(Array(6).fill([0,1]));
let largerBudgets=[[0,0,2,0,0,0],[0,0,0,2,0,0],[1,1,1,1,0,0],[1,0,1,2,0,1],[0,1,2,0,1,1],[2,0,0,0,0,0],[0,0,0,0,1,2],[0,1,0,1,1,0]];
for(let lens of lengths){
 let clean=prod(lens.map(n=>words(n)));
 let outputs=prod(lens.map(n=>['*',...words(n,'01?')]));
 let Bset=lens.reduce((x,y)=>x+y,0)<=4?smallBudgets:largerBudgets;
 for(let B of Bset){
  let [ET,ST,ES,SS,EL,SL]=B,T=2*ET+ST,S=2*ES+SS,L=2*EL+SL;
  let balls=clean.map(C=>{
   let allowed=new Set();
   for(let O of outputs){if(canObserve(C,O,B))allowed.add(JSON.stringify(O));observations++}
   if(lens.join(',')==='0,1,2'||lens.join(',')==='1,1'){
    let literal=operationBall(C,B);
    assert(literal.size===allowed.size&&[...literal].every(x=>allowed.has(x)),'literal channel enumeration');
    operational++;
   }
   return allowed;
  });
  for(let i=0;i<clean.length;i++)for(let j=i;j<clean.length;j++){
   let A=balls[i],D=balls[j];if(A.size>D.size)[A,D]=[D,A];
   let intersects=[...A].some(x=>D.has(x));
   let ds=clean[i].map((x,h)=>dist(x,clean[j][h]));
   assert(intersects===(metric(ds,T,L)<=S),'hierarchical ball criterion '+JSON.stringify({lens,B,ds}));
   ballPairs++;
  }
  ballPanels++;
 }
}
// Actual trace formula with phase indexed by history length.
function trace(w,A,h,v){let z=h,t=[];for(let b of v){z+=b;t.push(z.endsWith(w)?A[z.length%A.length]:0)}return t.join('');}
function eligible(w,A,h){
 let m=0;
 for(let i=1;i<w.length;i++)if(h.endsWith(w.slice(0,i))&&A[(h.length+w.length-i)%A.length]!==0)m=i;
 return m;
}
function pad(w,q,r,j){let b=w[0]==='0'?'1':'0',n=Math.max(1,w.length);n+=(r-(n+j)%q+q)%q;return b.repeat(n)+w.slice(0,j);}
function sweep(w,q,v,reps){
 let b=w||'0';
 for(let k=0;k<reps;k++)for(let r=0;r<q;r++){
  let p=(r-(v.length+b.length)%q+q)%q;
  v+='0'.repeat(p)+b;
  assert(v.length%q===r&&v.endsWith(w));
 }
 return v;
}
function primitive(A){return !A.slice(1).some((_,r)=>A.every((x,i)=>x===A[(i+r+1)%A.length]));}
const budgets=[[0,0,0,0,0,0],[0,0,1,0,0,0],[0,0,0,2,0,0],[1,0,0,0,0,0],[0,1,0,0,0,0],[1,1,1,2,0,0],[2,0,0,1,0,0],[0,1,0,1,0,1],[1,0,1,0,1,0]];
let reporterPanels=0,historyChecks=0,witnesses=0,witnessTests=0,suitePanels=0,robustPairs=0,impossiblePanels=0,phaseOnlyPanels=0;
for(let d=0;d<=4;d++)for(let w of words(d))for(let q=1;q<=4;q++)for(let A of words(q,q===4?'01':'012').map(v=>[...v].map(Number)))if(primitive(A)){
 let active=A.some(x=>x!==0),reps=[],refs=new Map();
 if(!active){reps.push('');}
 else for(let r=0;r<q;r++)for(let j=0;j<Math.max(1,d);j++)if(j===0||A[(r+d-j)%q]){
  let h=pad(w,q,r,j);assert(h.length%q===r&&eligible(w,A,h)===j);
  reps.push(h);refs.set(r+','+j,h);
 }
 let bound=Math.max(1,d)+q-1;
 let tests=words(bound);
 let signatures=reps.map(h=>tests.map(v=>trace(w,A,h,v)).join('|'));
 assert(new Set(signatures).size===reps.length);
 for(let n=0;n<d+q;n++)for(let h of words(n)){
  let rep=active?refs.get((h.length%q)+','+eligible(w,A,h)):'';
  assert(rep!==undefined);
  for(let v of tests){assert(trace(w,A,h,v)===trace(w,A,rep,v),'actual eligible history');historyChecks++}
 }
 let t=w.slice(1),suffs=[...t].map((_,i)=>t.slice(i));
 let P=suffs.filter(y=>!suffs.some(z=>z!==y&&z.startsWith(y)));
 let R=active?P.length:0;
 for(let y of active?P:[]){
  let j=d-y.length;
  let r=[...A.keys()].find(r=>A[(r+y.length)%q]!==0);
  let a=refs.get(r+','+j);
  let wpre=w.slice(0,j),short=0;
  for(let i=1;i<j;i++)if(wpre.endsWith(w.slice(0,i))&&A[(r+d-i)%q]!==0)short=i;
  let b=refs.get(r+','+short);
  assert(a!==b);
  for(let v of words(bound+1)){
   assert(dist(trace(w,A,a,v),trace(w,A,b,v))===Number(v.startsWith(y)),'literal one-slot witness');witnessTests++;
  }
  witnesses++;
 }
 for(let B of budgets){
  let [ET,ST,ES,SS,EL,SL]=B,T=2*ET+ST,S=2*ES+SS,L=2*EL+SL;
  if(R&&L){impossiblePanels++;continue;}
  let suite=R?P.flatMap(y=>Array(T+S+1).fill(y)):active&&q>1?Array(T+1).fill(''):[];
  if(active&&q>1)suite=suite.map(v=>sweep(w,q,v,S+L+1));
  assert(suite.length===(R?R*(T+S+1):active&&q>1?T+1:0));
  if(!R&&active&&q>1)phaseOnlyPanels++;
  let out=reps.map(h=>suite.map(v=>trace(w,A,h,v)));
  for(let i=0;i<reps.length;i++)for(let j=i+1;j<reps.length;j++){
   let ds=out[i].map((x,h)=>dist(x,out[j][h]));
   assert(metric(ds,T,L)>S,'robust scheme');robustPairs++;
  }
  suitePanels++;
 }
 reporterPanels++;
}
console.log(JSON.stringify({ballPanels,ballPairs,observations,operational,reporterPanels,historyChecks,witnesses,witnessTests,suitePanels,robustPairs,impossiblePanels,phaseOnlyPanels}));
