\\ Real components and rational anchors on the twenty-four four-cycle bases (PARI/GP 2.15.4).
\\ Run: gp -q four-cycle-real-components.gp
default(parisizemax,2000000000);
V=[4,24,25,88;32,-12,14,2;10,30,29,-4];q=matdiagonal([1,7,7])/7884;G=V~*q*V;
scales=[1,772/675,4/3,773/507];
checks=0;
ok(c,msg)=if(!c,error(msg));checks++;
\\ x: Gram entry on the missing edge 1j, y: on the opposite edge; cross block sqrt(r)*[a,b;c,d]
setup(j,r,sg)={my(k=setminus([1,2,3,4],[1,j]));a=G[1,k[1]];b=G[1,k[2]];c=G[j,k[1]];d=sg*G[j,k[2]];
  F=(1-x^2)*(1-y^2)-r*(a^2+b^2+c^2+d^2)+2*r*((a*c+b*d)*x+(a*b+c*d)*y-(a*d+b*c)*x*y)+r^2*(a*d-b*c)^2;
  D1=1-x^2-r*(a^2+c^2)+2*r*a*c*x;D2=1-x^2-r*(b^2+d^2)+2*r*b*d*x;quart=D1*D2;
  ok(poldisc(F,y)==4*quart&&poldisc(quart)!=0,"base curve");};
\\ metric and residual of the four anchors in the basis of the first three scaled anchors
resid(r,X,Y)={my(Q=[1,X,a;X,1,c;a,c,1/r],v=Q^-1*[b,d,Y/r]~);[Q,(7/3)*Q^-1-matdiagonal([1,1,r])-r*v*v~]};
\\ exact sign of u+v*sqrt(De) for a nonsquare De>0, given as Mod(u+v*s,s^2-De)
sgn2(z,De)={my(l=lift(z),u=polcoef(l,0,s),v=polcoef(l,1,s));
  if(!v,return(sign(u)));if(!u,return(sign(v)));if(sign(u)==sign(v),return(sign(u)));sign(u)*sign(u^2-v^2*De)};
posdef(M,De)=sgn2(M[1,1],De)>0&&sgn2(matdet(M[1..2,1..2]),De)>0&&sgn2(matdet(M),De)>0;
\\ a real anchor on the oval with positive definite metric and residual
feasible(r)={my(rt=polrootsreal(quart));if(#rt<4,return(0));
  forstep(t=1,199,2,my(x0=bestappr(rt[2]+(rt[3]-rt[2])*t/200,10^6));if(x0<=rt[2]||x0>=rt[3]||abs(x0)>=1,next);
    my(De=subst(quart,x,x0),f=subst(F,x,x0),A2=polcoef(f,2,y),A1=polcoef(f,1,y));if(issquare(De),next);
    forstep(e=1,-1,-2,my(Y=Mod((-A1+e*2*s)/(2*A2),s^2-De),R=resid(r,x0,Y));
      if(posdef(Mod(R[1],s^2-De),De)&&posdef(R[2],De),return([x0,e]))));0};
\\ the point with abscissa X0 lies on the bounded real component
onegg(E,X0)={my(f=4*x^3+E.b2*x^2+2*E.b4*x+E.b6);ok(polsturm(f)==3,"three real roots");
  if(subst(f,x,X0)==0,f=f/(x-X0));polsturm(f,[X0,+oo])>0};
\\ component of the image of a real point of a 2-covering [R,P] returned by ell2cover
coverimage(E,cv)={my(R=cv[1],A=simplify(cv[2][1]*y^2),x0,rt=polrootsreal(R));ok(type(A)=="t_POL"&&poldegree(A,y)==0,"covering map");
  if(pollead(R)>0,x0=if(#rt,floor(rt[#rt])+1,0),ok(#rt>=2,"real points");x0=bestappr((rt[1]+rt[2])/2,10^9);if(subst(R,x,x0)<=0,x0=bestappr((rt[#rt-1]+rt[#rt])/2,10^9)));
  ok(subst(R,x,x0)>0,"real point");onegg(E,subst(A,x,x0)/subst(R,x,x0))};
\\ no nonempty subset sum of the points lies in 2E(Q): its reduction is not a double at some good prime
indep(E,pts)={my(k=#pts,alive=Set([1..2^k-1]));
  forprime(p=5,400,if(E.disc%p==0||!#alive,next);if(vecsum(apply(P->denominator(P[1])%p==0,pts)),next);
    my(ep=ellinit(E,p),dbl=Set([[0]]),ev=apply(P->Mod(1,p)*P,pts));
    for(xv=0,p-1,foreach(ellordinate(ep,xv),yv,dbl=setunion(dbl,[ellmul(ep,[Mod(xv,p),yv],2)])));
    alive=select(m->my(Q=[0]);for(i=1,k,if(bittest(m,i-1),Q=elladd(ep,Q,ev[i])));setsearch(dbl,Q),alive));!#alive};
\\ rational points: one on the oval (type A), or four independent classes on the identity component
WIT=[[2,1,1,[23941508874, 0]],\
[2,1,-1,[1153840644896, 0]],\
[2,2,1,[116412543433574323, 0]],\
[2,2,-1,[113537920404680777, 0]],\
[2,3,1,[1852160716691, 0]],\
[2,3,-1,[1774987556905, 0]],\
[3,1,1,[7474494993241683/3523129, 923689434659498476123835/6612913133]],\
[3,1,-1,[-221755815017, 142593758822585631]],\
[4,1,1,[1630429869, 194419339967890]],\
[4,1,-1,[-276655148793, 132905984762355624]],\
[3,2,1,[[78296312705162903, 0], [157615993209590378, 46034107071033925013206050], [91596565491589178, 8231521664582356567730850], [15614536825991561378426/124609, 1169881510724888563262652442649058/43986977]]],\
[3,4,-1,[[151061804033405209, 0], [1483282120086234640054248/3916441, 1532728040150012639921449840828436644/7750636739], [325114032311901088, 148049864325814933086135804], [1466659279170398730855888/3806401, 1515555095101355050690740338123667796/7426288351]]],\
[4,3,1,[[1470990599303, 0], [2473037997746, 2475875228578359426], [130714376423448962/22201, 43798003795984133979819354/3307949], [3052953624223154/1681, 61856031643494887743602/68921]]],\
[3,3,1,[[1431986006487, 0], [2310512727090, 2197927332619672626], [3229980348162, 4627502829446935410], [3258576231114, 4708297732459126050]]],\
[3,4,1,[[3068876896628131, 0], [5411082921105970, 281515992361612528974948], [1143687538355345520394/255025, 22638110808691485127581831152628/128787625], [7938678267538282, 605698386906546891472788]]],\
[4,3,-1,[[1480313132509, 0], [12058703531326901640/4609609, 28076275027133540191455908086/9896830523], [1819333854184, 897076684908049410], [4046283562216, 6933087282280026114]]]];
\\ Expected type of each branch: rows j=2,3,4; columns r in scales, sign +,-
TYPE=[["A","A","A","A","A","A","N","N"],["A","A","R","R","C","R","C","R"],["A","A","R","R","R","C","R","R"]];
{cnt=Map();
for(j=2,4,for(k=1,4,forstep(sg=1,-1,-2,my(r=scales[k],ty=TYPE[j-1][2*k-1+(sg<0)]);setup(j,r,sg);
  if(ty=="N",
    \\ the row of the third anchor already has squared readings summing to more than 7/3
    ok(1+r*(a^2+c^2)>7/3,"row sum");print([j,k,sg,ty]);next);
  my(w=feasible(r));ok(w,"no feasible real anchor");
  \\ six rational points at x=1,-1,infinity on w^2=D1*D2, two rational torsion points
  ok(subst(quart,x,1)&&subst(quart,x,-1)&&issquare(subst(quart,x,1))&&issquare(subst(quart,x,-1))&&pollead(quart)==1,"rational boundary points");
  my(E=ellminimalmodel(ellinit(ellfromeqn(y^2-quart))),tor=elltors(E),R=ellrank(E),wit=select(v->v[1..3]==[j,k,sg],WIT));
  ok(tor[1]==2,"torsion");
  if(ty=="A",my(P=wit[1][4]);ok(ellisoncurve(E,P)&&onegg(E,P[1]),"oval witness"));
  if(ty=="R"&&!#wit,my(cv=ell2cover(E));ok(#cv==1+R[2]+R[3],"Selmer basis");
    ok(!vecsum(apply(z->coverimage(E,z),cv)),"Selmer class on the oval"));
  if(ty=="R"&&#wit,ok(R[2]==3,"rank bound"));
  if(ty=="R"&&#wit||ty=="C",my(P=wit[1][4]);ok(#P==4&&vecmin(apply(z->ellisoncurve(E,z),P)),"classes");
    ok(ellorder(E,P[1])==2,"two-torsion");ok(!vecsum(apply(z->onegg(E,z[1]),P)),"class on the oval");ok(indep(E,P),"independence"));
  if(ty=="C",ok(R[2]==4,"rank bound");
    if(R[3]==0,my(cv=ell2cover(E));ok(#cv==5&&vecsum(apply(z->coverimage(E,z),cv)),"real image of the Selmer group")));
  print([j,k,sg,ty,"feasible x",w[1],"rank bounds",R[1..3]]))));
print("PASS ",checks," checks");}
