\\ Global two-isogeny sieve on the first original four-cycle branch (missing edges 12, 34, scale 1).
\\ PARI/GP 2.15.4. Run from this directory: gp -q first-branch-two-isogeny-sieve.gp
default(parisizemax,1000000000);
default(recover,0);
checks=0;ok(c,msg)=if(!c,error(msg));checks++;
V=[4,24,25,88;32,-12,14,2;10,30,29,-4];G=V~*matdiagonal([1,7,7])*V/7884;
\\ cross entries of the missing edges 12 and 34
ca=G[1,3];cb=G[1,4];cc=G[2,3];cd=G[2,4];
A=ca*cc+cb*cd;B=ca*cb+cc*cd;C=ca*cd+cb*cc;N=ca^2+cb^2+cc^2+cd^2;
F=(1-x^2)*(1-y^2)-N+2*(A*x+B*y-C*x*y)+(ca*cd-cb*cc)^2;g=25/27-(x^2+y^2+N)/3-2*(A*x+B*y);
D1=1-x^2-ca^2-cc^2+2*ca*cc*x;D2=1-x^2-cb^2-cd^2+2*cb*cd*x;h=D1*D2;
aa=polcoef(h,3)/2;bb=(polcoef(h,2)-aa^2)/2;q=x^2+aa*x+bb;L=polcoef(h-q^2,1);M=polcoef(h-q^2,0);
E=ellinit([0,aa^2-4*bb,0,2*aa*L-4*M,L^2]);f=T^3+E.a2*T^2+E.a4*T+E.a6;
t0=2*bb+polcoef(D1,0)+polcoef(D2,0);
\\ Section 1: the Weierstrass model and the Kummer value of an anchor
w=(1-x^2)*y-B+C*x;
ok(w^2-h+(1-x^2)*F==0,"w^2=D1 D2 on F=0");
ok(q^2-h==-(L*x+M),"q^2 agrees with D1 D2 in degrees 2,3,4");
tt=2*(W+q);uu=2*tt*x+aa*tt+L;
ok(lift(Mod(uu^2-subst(f,T,tt),W^2-h))==0,"(t,u) lies on E");
ok(2*q-t0==-D1-D2 && subst(f,T,t0)==0,"t-t0=(w-D1)^2/(-D1)");
ok(lift(Mod((tt-t0)*(-D1)-(W-D1)^2,W^2-h))==0,"Kummer identity");
ok((2*3*73)^30%denominator(content([ca,cb,cc,cd,aa,bb,L,M,E.a2,E.a4,E.a6]))==0,"coefficients are integral away from 2,3,73");
pt(X,Y)={my(t=2*((1-X^2)*Y-B+C*X+subst(q,x,X)));[t,2*t*X+aa*t+L]};
sq(z)=core(numerator(z)*denominator(z));
kap(P)=if(#P==1,1,if(P[1]==t0,sq(subst(deriv(f),T,t0)),sq(P[1]-t0)));
\\ Section 2: Mordell-Weil group modulo 2
E0=ellminimalmodel(E,&cg);
R=ellrank(E0);print("ellrank ",R[1..3]);
ok(R[2]==4,"2-descent with the Cassels-Tate pairing bounds the rank by 4");
ok(elltors(E0)[1]==2,"torsion of order 2");
P=apply(z->ellchangepointinv(z,cg),[[23941508874,0],[23918942895,11406287267595],[24003666330,4481474880780],[108652193475,33510146137941825],[70097304795,15847679336247495]]);
ok(vecmin(apply(z->ellisoncurve(E,z),P)) && P[1]==[t0,0],"T and four points on E");
red(Q,p)=if(#Q==1||denominator(Q[1])%p==0,[0],Mod(1,p)*Q);
sumred(ep,m,p)={my(S=[0]);for(i=1,5,if(bittest(m,i-1),S=elladd(ep,S,red(P[i],p))));S};
twice(ep,p)={my(s=List([[0]]));for(X=0,p-1,foreach(ellordinate(ep,X),Y,listput(s,ellmul(ep,[Mod(X,p),Y],2))));Set(Vec(s))};
left=[1..31];
{forprime(l=5,100,if(denominator(content([E.a2,E.a4,E.a6]))%l==0||valuation(E.disc,l),next);
  my(ep=ellinit(E,l),tw=twice(ep,l),n=#left);left=select(m->setsearch(tw,sumred(ep,m,l)),left);
  if(#left<n,print("l=",l,": ",#left," masks may lie in 2E"));if(!#left,break));}
ok(#left==0,"T,P1,...,P4 independent modulo 2E(Q)");
ok(apply(kap,P)==[-1067015269239,-219,1,1,1],"Kummer values");
kT=kap(P[1]);kP=kap(P[2]);
ok(#Set([1,kT,kP,sq(kT*kP)])==4 && sq(kT*kP)!=-219 && kT!=-219,"Kummer value -219 forces m0 even, m1 odd");
\\ forced residue points at a prime p with odd v_p(d) (n0 is one of the three spectral values)
forced(p)={my(s=List(),n0=Mod([11/3,17/12,19/9],p));for(X=0,p-1,for(Y=0,p-1,my(v=Mod(subst(subst([F,g],x,X),y,Y),p),n=Mod(X^2+Y^2+N,p));if(v==[0,0]&&setsearch(Set(n0),n),listput(s,[X,Y]))));Vec(s)};
\\ Section 3: the prime 990923
p=990923;ok(isprime(p) && valuation(E.disc,p)==0,"good prime");
ep=ellinit(E,p);ok(ellcard(ep)==989760 && 989760==4*247440,"order");
im=apply(z->lift(ellmul(ep,red(z,p),247440)),P);print(im);
ok(im==[[0],[321827,0],[0],[0],[0]],"images of T,P1,...,P4 under 247440");
res=polresultant(F,g,y);ok(poldegree(res)==8 && pollead(subst(g,x,0))==-1/3,"resultant in y");
zz=List();{foreach(polrootsmod(res,p),X,foreach(polrootsmod(gcd(Mod(1,p)*subst(F,x,X),Mod(1,p)*subst(g,x,X)),p),Y,listput(zz,[lift(X),lift(Y)])));}zz=Vec(zz);
print(zz);
ok(zz==[[177649,435998],[920643,253362]],"common zeros of F,g mod 990923");
ok(Mod(177649^2+435998^2+N,p)==Mod(17/12,p) && !setsearch(Set(Mod([11/3,17/12,19/9],p)),Mod(920643^2+253362^2+N,p)),"spectral test");
ok(lift(ellmul(ep,Mod(pt(177649,435998),p),247440))==[0],"forced anchor has image O");
\\ Section 4: the primes 17 and 31
nsadd(a2,a4,a6,p,P1,P2)={if(P1==[0],return(P2));if(P2==[0],return(P1));if(P1[1]==P2[1]&&P1[2]+P2[2]==0,return([0]));
  my(l=if(P1==P2,(3*P1[1]^2+2*a2*P1[1]+a4)/(2*P1[2]),(P2[2]-P1[2])/(P2[1]-P1[1])),X=l^2-a2-P1[1]-P2[1]);[X,l*(P1[1]-X)-P1[2]]};
masks(p)={my(c=Mod([E.a2,E.a4,E.a6],p),ff(X)=X^3+c[1]*X^2+c[2]*X+c[3],df(X)=3*X^2+2*c[1]*X+c[2]);my(ns=List([[0]]));for(X=0,p-1,for(Y=0,p-1,my(X1=Mod(X,p),Y1=Mod(Y,p));if(Y1^2==ff(X1)&&(Y1!=0||df(X1)!=0),listput(ns,[X1,Y1]))));ns=Vec(ns);my(add(U,V)=nsadd(c[1],c[2],c[3],p,U,V),tw=Set(apply(U->add(U,U),ns)),fz=forced(p));ok(#fz==1,"one forced residue point");my(R0=Mod(pt(fz[1][1],fz[1][2]),p));ok(setsearch(Set(ns),R0),"forced point is nonsingular");my(Pr=apply(z->red(z,p),P));ok(vecmin(apply(U->setsearch(Set(ns),U)>0,Pr)),"generators reduce to nonsingular points");my(out=List());forstep(m=2,30,4,my(S=[0]);for(i=1,5,if(bittest(m,i-1),S=add(S,Pr[i])));if(setsearch(tw,add(R0,if(S==[0],S,[S[1],-S[2]]))),listput(out,m)));print("p=",p," residue ",fz[1]," image ",lift(R0)," |Ens|=",#ns," |2Ens|=",#tw," masks ",Vec(out));Vec(out)};
ok(valuation(E.disc,17)==1,"I1 at 17");ok(valuation(E.disc,31)==0,"good at 31");
m17=masks(17);m31=masks(31);
ok(m17==[2,10,18,26] && m31==[6,14,22,30],"admissible masks");
ok(#setintersect(Set(m17),Set(m31))==0,"17 and 31 cannot both divide d");
\\ Section 5: counts on the lists of the determinant covers
cl(t,p)={my(v=valuation(t,p),u=t/p^v);if(p==2,return(2^(v%2)*lift(Mod(u,8))));my(n=2);while(kronecker(n,p)!=-1,n++);p^(v%2)*if(kronecker(u,p)==1,1,n)};
src=readstr("four-cycle-determinant-covers.gp");
line=select(s->#s>5&&Vec(s)[1..5]==Vec("rows="),src);ok(#line==1,"list of the determinant covers");
eval(line[1]);L1=rows[1][3];ok(rows[1][1..2]==[2,1]&&#L1==128,"128 classes");
L96=select(d->cl(d,17)!=cl(17,17),L1);ok(#L96==96,"96 everywhere locally soluble");
ok(#select(d->d%990923==0,L96)==48,"48 of 96 divisible by 990923");
L48=select(d->d%73==0,L96);ok(#L48==48 && #select(d->d%990923==0,L48)==24,"24 of the 48 with 73|d");
L24=select(d->d%990923,L48);
both=select(d->d%(17*31)==0,L24);print("17*31 | d: ",both);
ok(both==[115413,152373622768047102643,2614058750959604741546116108022573,31060819995235205737115711243969901799210948560627],"four classes divisible by 17*31");
print("PASS ",checks," checks");
