\\ Mordell-Weil group, Kummer images, marking classes and the Selmer bound
\\ for the anchor curves of the three original four-cycles (PARI/GP).
\\ See genus-nine-anchor-covers.md, Sections 1, 4, 5 and 6.
default(parisizemax,1000000000);
V=[4,24,25,88;32,-12,14,2;10,30,29,-4];G=V~*matdiagonal([1,7,7])*V/7884;
checks=0;
ok(c,msg)=if(!c,error(msg));checks++;
\\ Missing edges 1j and its opposite; known cross block [a,b;c,d].
setup(j)={my(kl=setminus([1,2,3,4],[1,j]));
  a=G[1,kl[1]];b=G[1,kl[2]];c=G[j,kl[1]];d=G[j,kl[2]];
  A=a*c+b*d;B=a*b+c*d;C=a*d+b*c;N=a^2+b^2+c^2+d^2;
  F=(1-x^2)*(1-y^2)-N+2*(A*x+B*y-C*x*y)+(a*d-b*c)^2;
  g=25/27-(x^2+y^2+N)/3-2*(A*x+B*y);
  D1=1-x^2-a^2-c^2+2*a*c*x;D2=1-x^2-b^2-d^2+2*b*d*x;
  x0=G[1,j];y0=G[kl[1],kl[2]];
  h=D1*D2;aa=polcoef(h,3)/2;bb=(polcoef(h,2)-aa^2)/2;q=x^2+aa*x+bb;
  ll=polcoef(h-q^2,1);mm=polcoef(h-q^2,0);
  cub=X^3+(aa^2-4*bb)*X^2+(2*aa*ll-4*mm)*X+ll^2;
  ee=ellinit([0,aa^2-4*bb,0,2*aa*ll-4*mm,ll^2]);
  e0=polcoef(D1,0)+polcoef(D2,0)+2*bb;};
\\ A 2-saturated basis of E(Q): the 2-torsion point and four points of infinite order.
GENS=[[[-69454912849/331237083024, 0], [-209019987715/993711249072, 1984960189135/1101715240455513], [-68853290065/331237083024, 395677940/558962577603], [250153616405/110412361008, 26628070782775/5030663198427], [377287605695/331237083024, 1399221747385/558962577603]], [[-268075129/82809270756, 0], [-9518693107/20702317689, 2963309449793/4533807573891], [2689162630/6900772563, 2568369520255/3353775465618], [-37600459435/62106953067, 313095072514070/367238413485171], [-5253684205/62106953067, 21243633349015/367238413485171]], [[-422960356/20702317689, 0], [-144936256465/248427812268, 304502800126525/367238413485171], [59542273248115/208927790117388, 771227726578450105055/1307660339307515985774], [55278832859635/417607152422508, 1132668627190782618475/3695324049588474691686], [-6694164804957707/99653421711207204, 115008673925407867913/161601999697117478096361]]];
\\ Expected Kummer images of E(Q) and Selmer groups of the dual 2-isogeny.
IMG=[[-1067015269239,-219,1,25964038218149],[-22298115030111091,-219,1,916360891648401],[-179707094971,-219,1,7385223081]];
SEL=[[-1067015269239,-219,1,25964038218149],[-22298115030111091,-11391997559,-80439,-219,1,1957349,2494847465421,916360891648401],[-179707094971,-219,1,7385223081]];
install("hyperell_locally_soluble","lGG","pari_local");
\\ Section 1: the anchor curve, the Weierstrass model and the Kummer function.
curve(j)={setup(j);
  my(w=(1-x^2)*y-(B-C*x));
  ok(w^2+(1-x^2)*F-h==0,"w^2=D1*D2 on F=0");
  ok(poldegree(h)==4&&pollead(h)==1&&poldisc(h)!=0,"separable quartic");
  \\ X=2(w+q), Y=2Xx+aa*X+ll is a birational map from w^2=h to E.
  my(Wv=varhigher("W"),XX=2*(Wv+q),YY=2*XX*x+aa*XX+ll,red=t->subst(lift(Mod(t,Wv^2-h)),Wv,Wv));
  ok(red(YY^2-subst(cub,X,XX))==0,"the map lands on E");
  ok(subst(cub,X,e0)==0,"e0 is the rational root");
  \\ X-e0 = -(D1-w)^2/D1 = -(D2-w)^2/D2 modulo w^2=h
  ok(2*q-e0+D1+D2==0,"2q-e0=-(D1+D2)");
  ok(red((XX-e0)*D1+(D1-Wv)^2)==0&&red((XX-e0)*D2+(D2-Wv)^2)==0,"Kummer function");
  \\ the original anchor: positive minors, D1/219 and g/219 are squares, g>0
  ok(substvec(F,[x,y],[x0,y0])==0,"anchor on F");
  my(gv=subst(subst(g,x,x0),y,y0),d1=subst(D1,x,x0),d2=subst(D2,x,x0));
  ok(d1>0&&d2>0&&gv>0,"positive definite anchor");
  ok(issquare(d1/219)&&issquare(gv/219),"anchor classes");
  ok(gv==219*(22477/431649)^2,"z at the anchor");
  \\ g has double poles with negative leading coefficient at the four points at infinity
  ok(polcoef(g,2,x)==-1/3&&polcoef(g,2,y)==-1/3&&poldegree(g,x)==2&&poldegree(g,y)==2,"poles of g");
  print([j,"anchor",[x0,y0],"D1/219=",d1/219,"g/219=",gv/219]);};
\\ Section 6: rank four and a 2-saturated basis.
ffpt(p,P)=if(#P==1||denominator(P[1])%p==0,[0],[Mod(P[1],p),Mod(P[2],p)]);
half(ep,P,p)={if(#P==1,return(1));
  my(ff=x^3+ep.a2*x^2+ep.a4*x+ep.a6,D=(3*x^2+2*ep.a2*x+ep.a4)^2-4*ff*(ep.a2+2*x+P[1]));
  foreach(polrootsmod(D,p),u,foreach(ellordinate(ep,u),w,if(ellmul(ep,[u,w],2)==P,return(1))));0};
kval(P)={my(t=P[1],z=if(t==e0,subst(deriv(cub,X),X,e0),t-e0));core(numerator(z)*denominator(z))};
mw(j)={setup(j);my(gens=GENS[j-1]);
  ok(vecmin(apply(P->ellisoncurve(ee,P),gens)),"points on E");
  ok(gens[1][1]==e0&&gens[1][2]==0,"2-torsion point");
  my(E0=ellminimalmodel(ee,&ch),R=ellrank(E0),G0=ellchangepoint(gens,ch));
  ok(elltors(E0)[1]==2,"torsion order two");
  \\ Section 4: E and the 2-isogenous curve E/<T> share these group orders; their gcd is two
  my(PR=[[23,41,43],[17,31,59],[19,29,43]][j-1]);
  ok(vecmax(apply(p->valuation(E0.disc,p),PR))==0&&gcd(apply(p->ellcard(E0,p),PR))==2,"elliptic torsion bound");
  ok(R[2]==4,"rank upper bound four");
  \\ every nonzero combination of the five points is not a double modulo some good prime
  my(remain=[1..31],acc=List());
  forprime(p=5,400,if(valuation(E0.disc,p),next);
    my(ep=ellinit(E0,p),Gp=apply(P->ffpt(p,P),G0),old=#remain);
    remain=select(k->half(ep,fold((s,u)->elladd(ep,s,u),vector(5,i,if(bittest(k,i-1),Gp[i],[0]))),p),remain);
    if(#remain<old,listput(acc,[p,#remain]));if(!#remain,break));
  ok(!#remain,"independent modulo 2E(Q)");
  my(img=Set(apply(k->core(prod(i=1,5,if(bittest(k,i-1),kval(gens[i]),1))),[0..31])));
  ok(img==Set(IMG[j-1]),"Kummer image");
  print([j,"rank bounds",R[1..2],"halving primes",Vec(acc),"Kummer image",img]);};
\\ Section 6: Selmer group of the dual isogeny, model Y^2=X(X^2+aX+b).
selmer(j)={setup(j);
  my(e=e0,ca=3*e+ee.a2,cb=3*e^2+2*ee.a2*e+ee.a4,u=lcm(denominator(ca),denominator(cb)));
  ca*=u^2;cb*=u^4;
  foreach(factor(abs(cb))[,1],p,my(k=min(valuation(ca,p)\2,valuation(cb,p)\4));ca/=p^(2*k);cb/=p^(4*k));
  ok(type(ca)=="t_INT"&&type(cb)=="t_INT"&&cb!=0&&ca^2-4*cb!=0,"integral model");
  my(pr=Vec(factor(abs(2*cb*(ca^2-4*cb)))[,1]),r=Vec(factor(abs(cb))[,1]),out=List());
  for(mask=0,2^#r-1,my(v=prod(i=1,#r,if(bittest(mask,i-1),r[i],1)));
    forstep(sg=-1,1,2,my(cc=sg*v,quart=cc*x^4+ca*x^2+cb/cc);
      if(cc<0&&polsturm(quart)==0,next);
      my(yes=1);foreach(pr,p,if(!pari_local(quart,p),yes=0;break));
      if(yes,listput(out,cc))));
  ok(Set(Vec(out))==Set(SEL[j-1]),"Selmer group");
  ok(setminus(Set(IMG[j-1]),Set(Vec(out)))==[],"image inside Selmer");
  print([j,"model a,b",ca,cb,"Selmer",vecsort(Vec(out))]);};
\\ Section 5: real components.
realcomp(j)={setup(j);my(el=polresultant(F,g,y));
  if(j==2,ok(polsturm(el)==6,"six real zeros");return);
  ok(polsturm(el)==0,"no real zero of g on E");
  print([j,"real zeros of Res_y(F,g)",0]);};
\\ Section 5: the unique common zero of the minors and the residue of g/d.
node(j,dd,p,alt)={setup(j);
  ok(valuation(dd,p)==0&&vecmin(apply(t->valuation(t,p),[a,b,c,d]))>=0,"integrality");
  my(P=gcd(D1*Mod(1,p),D2*Mod(1,p)),X0,Y0,gr);
  ok(poldegree(P)==1,"one common zero");
  X0=polrootsmod(P,p)[1];ok((1-X0^2)!=0,"x0^2 != 1");
  Y0=(B-C*X0)/(1-X0^2);gr=subst(subst(g,x,X0),y,Y0)/dd;
  ok(gr!=0&&kronecker(lift(gr),p)==-1,"nonsquare unit");
  ok(valuation(alt,p)%2==1&&valuation(219,p)==0,"valuations of the alternative classes");
  print([j,p,"common zero",[lift(X0),lift(Y0)],"g/d",lift(gr),"odd classes",alt]);};
\\ Section 6: the branch factors at a prime dividing d once.
branch(j,dd,p)={setup(j);my(E0=ellminimalmodel(ee),el=polresultant(F,g,y),f=el/pollead(el),fa);
  ok(valuation(dd,p)==1&&valuation(E0.disc,p)==0,"ramified twist, good reduction");
  ok(valuation(pollead(el),p)==0&&valuation(poldisc(f),p)==0&&valuation(content(f),p)>=0,"simple zeros mod p");
  fa=Vec(factormod(f,p)[,1]);
  ok(vecsort(apply(poldegree,fa))==[1,7],"factor degrees");
  foreach(fa,z,my(nm=lift(polresultant(z,-D1*Mod(1,p),x)));ok(nm!=0&&kronecker(nm,p)==1,"square norms"));
  print([j,p,"factor degrees",vecsort(apply(poldegree,fa))]);};
for(j=2,4,curve(j));
for(j=2,4,mw(j);selmer(j);realcomp(j));
d3=219*175146367001;d4=9079364266581311294697503085620688577430691617303763107243859;
ok(d4==219*41458284322289092669851612263108167020231468572163301859561&&isprime(175146367001)&&isprime(41458284322289092669851612263108167020231468572163301859561),"the two twists");
node(3,d3,41,-22298115030111091);node(4,d4,2461741027,-179707094971);
branch(3,d3,175146367001);
\\ the positive Selmer classes after the real place, then the two local conditions
{my(pos3=select(t->t>0,SEL[2]),pos4=select(t->t>0,SEL[3]),p=175146367001);
  my(left3=select(t->valuation(t,41)%2==0&&kronecker(t,p)==1,pos3),left4=select(t->valuation(t,2461741027)%2==0,pos4));
  ok(left3==[1]&&left4==[1],"trivial Selmer groups");
  print(["positive Selmer classes",pos3,pos4,"left",left3,left4]);}
print("PASS ",checks," checks");
