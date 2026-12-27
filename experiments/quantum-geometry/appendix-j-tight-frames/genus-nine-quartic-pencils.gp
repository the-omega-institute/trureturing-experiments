\\ Local existence of degree-four maps independent of the elliptic base on the
\\ determinant quotients C_d of the three original four-cycles (PARI/GP).
\\ See genus-nine-anchor-covers.md, Section 12.
default(parisizemax,1000000000);
V=[4,24,25,88;32,-12,14,2;10,30,29,-4];G=V~*matdiagonal([1,7,7])*V/7884;
checks=0;
ok(c,msg)=if(!c,error(msg));checks++;
\\ Input: the 24, 2 and 2 square classes d with b=219 (Section 0 of the note).
P0=304672296151241;Q0=67948812117168899730865225963;
D24=[219, 949, 1241, 2263, 88257, 115413, 66723232857121779, 289134009047527709, 14745834461423913159, 689473406190258383, 26889462841420076937, 152373622768047102643, 4960263284553329680353161495299, 193450268097579857533773298316661, 252973427512219813698011236260249, 461304485463459660272844019062807, 1998986103674991861182324082605497, 2614058750959604741546116108022573, 1511254804419559467577273937817832034214516059, 58938937372362819235513683574895449334366126301, 333987311776722642334577540257740879561408049039, 140546696811019030484686476217058379181949993487, 609035686181082465433641396940586309788449971777, 31060819995235205737115711243969901799210948560627];
DS=[D24,[219,219*175146367001],[219,219*41458284322289092669851612263108167020231468572163301859561]];
\\ Expected survivors: classes with a local degree-four map at every place.
PASS8=[219, 949, 66723232857121779, 289134009047527709, 4960263284553329680353161495299, 193450268097579857533773298316661, 1511254804419559467577273937817832034214516059, 58938937372362819235513683574895449334366126301];
\\ The three quadrics of the canonical model in (t,x,y,w,z), w=xy: Q0=tw-xy, Q1, and
\\ Q2+3dz^2; B0,B1,B2 are their Gram matrices on (t,x,y,w).
net(j)={my(kl=setminus([1,2,3,4],[1,j]));
  a=G[1,kl[1]];b=G[1,kl[2]];c=G[j,kl[1]];d=G[j,kl[2]];
  A=a*c+b*d;B=a*b+c*d;C=a*d+b*c;N=a^2+b^2+c^2+d^2;
  B0=[0,0,0,1/2;0,0,-1/2,0;0,-1/2,0,0;1/2,0,0,0];
  B1=[1-N+(a*d-b*c)^2,A,B,-C;A,-1,0,0;B,0,-1,0;-C,0,0,1];
  B2=[N-25/9,3*A,3*B,0;3*A,1,0,0;3*B,0,1,0;0,0,0,0];
  S=x*B0+y*B1+z*B2;form=matdet(S);quart=subst(form,z,1);gamma4=subst(subst(form,z,0),y,1);
  minor3=vector(4,i,my(ii=setminus([1,2,3,4],[i]));3*z*matdet(vecextract(S,ii,ii)));
  Lc=25/9-N+9*(A^2+B^2);
  SP=vector(2,i,B2-3*B1+[8,-8][i]*B0);};
\\ Ruppert's matrix for f of degree four: closed forms (G dx+H dy)/f with deg G,H<=3.
monoms(n)={my(L=List());for(i=0,n,for(k=0,n-i,listput(L,[i,k])));Vec(L)};
ruppert(f)={my(bas=apply(e->x^e[1]*y^e[2],monoms(3)),rows=monoms(6),
  ve=concat(apply(v->f*deriv(v,y)-v*deriv(f,y),bas),apply(v->v*deriv(f,x)-f*deriv(v,x),bas)));
  matrix(#rows,#ve,i,k,polcoef(polcoef(ve[k],rows[i][2],y),rows[i][1],x))};
\\ Section 12: the canonical net, the parameter quartic and its rank conditions.
geometry(j)={net(j);
  \\ Q0 and Q1 vanish identically on the anchor curve, Q2+3dz^2 on C_d
  my(vv=[1,x,y,x*y]~,gg=25/27-(x^2+y^2+N)/3-2*(A*x+B*y),F=(1-x^2)*(1-y^2)-N+2*(A*x+B*y-C*x*y)+(a*d-b*c)^2);
  ok(vv~*B0*vv==0&&vv~*B1*vv==F&&vv~*B2*vv==-3*gg,"canonical quadrics");
  ok(substvec(form,[x,y,z],[t*x,t*y,t*z])==t^4*form&&poldegree(quart)==4,"plane quartic");
  ok(poldegree(gamma4)==4&&poldisc(gamma4)!=0&&polsturm(gamma4)==4,"four real simple points at infinity");
  ok(A!=B&&A!=-B&&Lc!=0,"rank conditions");
  ok(matrank(SP[1])==3&&matrank(SP[2])==3,"special matrices");
  \\ symbolic form of the rank analysis at nu=1
  my(s=subst(S,z,1));
  ok(matdet(vecextract(s,[2,3,4],[2,3,4]))==y*((1-y)^2-x^2/4),"minor on x,y,w");
  \\ geometric integrality for p outside the Smith primes (Ruppert)
  my(f0=quart/content(quart),Q=ruppert(f0),sn=matsnf(Q),nz=select(e->e!=0,sn));
  ok(denominator(content(f0))==1&&content(f0)==1,"primitive integral quartic");
  ok(#nz==19,"rank nineteen");
  [vecprod(nz),content(Q)]};
\\ local square classes
sqcl(v,p)={if(v==0||padicprec(v,p)<=valuation(v,p)+if(p==2,2,0),return(0));if(issquare(v),1,-1)};
canon(dd,p)={my(e=valuation(dd,p),u=dd/p^e);if(p==2,return(2^(e%2)*lift(Mod(u,8))));
  my(k=2);while(kronecker(k,p)!=-1,k++);p^(e%2)*if(kronecker(u,p)==1,1,k)};
\\ a p-adic point of Gamma with 3*h*nu*R a nonzero square: search on lines x or y = const
tryr(p,h)={if(#polrootspadic(gamma4,p,40)>0,return(["branch"]));
  for(sw=0,1,for(k=-3,3,for(t0=-20,45,my(w=t0*p^k,poly=if(sw,subst(quart,y,w),subst(quart,x,w)));if(poly==0,next);
    foreach(Vec(polrootspadic(poly,p,40)),e,my(X=if(sw,e,w),Y=if(sw,w,e),K=X*B0+Y*B1+B2);
      for(i=1,4,my(ix=setminus([1,2,3,4],[i]),m=3*h*matdet(vecextract(K,ix,ix)));if(sqcl(m+O(p^30),p)==1,return([sw,w,i])))))));[]};
\\ residue disks in the three charts (1,u,v), (v,1,u) with v in pZ_p, (u,v,1) with u,v in pZ_p
state(p,h,ch,U,W)={my(o=[1,U,W],vv=vector(3,i,o[1+(i-1+3-ch)%3]),f=substvec(form,[x,y,z],vv));if(f!=0,return(-1));
  for(i=1,4,if(sqcl(h*substvec(minor3[i],[x,y,z],vv),p)<0,return(-1)));0};
balls(p,h,cap=30000)={my(L=List());
  for(ch=0,2,for(u=0,p-1,for(v=0,p-1,if((ch==1&&v)||(ch==2&&(u||v)),next);listput(L,[ch,u,v]))));
  for(n=1,18,my(keep=List(),m=p^n);
    foreach(Vec(L),q,if(state(p,h,q[1],q[2]+O(p^n),q[3]+O(p^n))>=0,listput(keep,q)));
    if(!#keep,return([-1,n]));if(#keep*p^2>cap,return([0,n,#keep]));
    L=List();foreach(Vec(keep),q,for(u=0,p-1,for(v=0,p-1,listput(L,q+[0,m*u,m*v])))));[0,19]};
\\ a smooth F_p-point with nu=1 where 3*h*nu*R is a nonzero square: Hensel lift
rrmod(p,h)={if(p<=3||valuation(content(form),p)<0||h%p==0,return([]));my(f=Mod(1,p)*quart);
  for(sw=0,1,for(i=0,min(80,p-1),my(ff=if(sw,subst(f,y,i),subst(f,x,i)));if(ff==0,next);
    foreach(Vec(polrootsmod(ff,p)),e,my(px=if(sw,e,i),py=if(sw,i,e),r=subst(deriv(ff),variable(ff),e));if(!r,next);
      foreach(minor3,m0,my(hh=Mod(1,p)*substvec(m0,[x,y,z],[px,py,1])*h);if(hh&&issquare(hh),return([sw,i,lift(e)]))))));[]};
\\ primes outside which the Hasse-Weil argument applies
badprimes(j,ds,smith)={my(nums=[smith,content(quart),poldisc(gamma4),pollead(gamma4),A-B,A+B,Lc,a,b,c,d],
  ss=setunion(Set(Vec(primes([2,1024]))),Set(Vec(factor(vecprod(ds))[,1]))));
  foreach(SP,K,nums=concat(nums,[content(vector(4,i,my(ix=setminus([1,2,3,4],[i]));matdet(vecextract(K,ix,ix))))]));
  foreach(nums,z0,ok(z0!=0,"nonzero invariant");ss=setunion(ss,Set(Vec(factor(abs(numerator(z0)*denominator(z0)))[,1]))));ss};
localmaps(j,ds)={my(gm=geometry(j),ps,un=List(),exc=Set(),rej=List());
  ok(gm[2]==1||vecmax(factor(gm[2])[,1])<=1024,"content of Ruppert's matrix");
  ps=badprimes(j,ds,gm[1]);
  foreach(ps,p,foreach(Set(apply(dd->canon(dd,p),ds)),h,
    if(p>3&&valuation(content(gamma4),p)>=0&&valuation(poldisc(gamma4)*pollead(gamma4),p)==0&&#polrootsmod(Mod(1,p)*gamma4,p),next);
    if(#rrmod(p,h),next);
    if(p<211,if(#tryr(p,h),next);my(vb=balls(p,h));
      if(vb[1]<0,exc=setunion(exc,Set(select(dd->canon(dd,p)==h,ds)));listput(rej,[p,h,vb[2]]);next));
    \\ p | d once, no point at infinity mod p and rank >= 3 at nu=1 modulo p: odd discriminant
    if(p>257&&h%p==0&&valuation(poldisc(gamma4)*pollead(gamma4),p)==0&&!#polrootsmod(Mod(1,p)*gamma4,p),
      my(qs=vector(2,i,matrank(Mod(1,p)*SP[i])));
      if(!valuation((A-B)*(A+B)*Lc,p)&&qs==[3,3],exc=setunion(exc,Set(select(dd->canon(dd,p)==h,ds)));listput(rej,[p,h,"odd"]);next));
    listput(un,[p,h])));
  ok(!#un,"every local case decided");
  print([j,"primes examined",#ps,"exclusions (p, class, depth)",Vec(rej)]);
  setminus(Set(ds),exc)};
\\ the 20 classes of the first branch: 17*31 does not divide d
D20=select(dd->dd%(17*31),D24);
ok(#D20==20,"twenty classes");
r2=localmaps(2,D20);ok(r2==Set(PASS8),"eight survivors on the first branch");
r3=localmaps(3,DS[2]);ok(r3==Set(DS[2]),"both survive on the second branch");
r4=localmaps(4,DS[3]);ok(r4==[219],"one survivor on the third branch");
print(["survivors",r2,r3,r4]);
print("PASS ",checks," checks");
