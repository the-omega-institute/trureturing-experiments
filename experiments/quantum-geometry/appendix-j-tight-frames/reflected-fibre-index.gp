\\ Index four of the direction torsor on the three original four-cycle bases (PARI/GP).
default(parisizemax,2000000000);
V=[4,24,25,88;32,-12,14,2;10,30,29,-4];q=matdiagonal([1,7,7])/7884;G=V~*q*V;
checks=0;
ok(c,msg)=if(!c,error(msg));checks++;
\\ Reflect anchor j in the q-plane of the two anchors other than i,j.
reflected(i,j)={my(kl=setminus([1,2,3,4],[i,j]),Z=matrix(3,2,a,b,V[a,kl[b]]),U=V);
  U[,j]=(2*Z*(Z~*q*Z)^-1*Z~*q-matid(3))*V[,j];U};
\\ A point of J(F_p) lies in 2J(F_p).
case(i,j,isrank1)={
  my(U=reflected(i,j),G1=U~*q*U);
  \\ the reflection changes only the entry (i,j): same signed four-cycle base, same scale
  for(a=1,4,for(b=1,4,if(Set([a,b])==Set([i,j]),ok(G1[a,b]!=G[a,b],"entry unchanged"),ok(G1[a,b]==G[a,b],"other entry changed"))));
  my(D=7/3*q^-1-U*U~,T=D*q,K=q-D^-1,S=trace((T-1)^2)/2,C=matdet(T-1)/2);
  ok(matdet(D)!=0&&poldisc(charpoly(T))!=0&&C!=0,"regularity");
  my(k=K[1,1],m=matdet(K[1..2,1..2]),d=matdet(K));
  ok(k!=0&&m!=0&&d!=0,"diagonalization");
  \\ K ~ <k, m/k, d/m>; the conic has a Q_19 point iff (-m,-k d/m)_19 = 1
  ok(hilbert(-m,-k*d/m,19)==-1,"conic splits at 19");
  my(J=ellminimalmodel(ellinit([0,S^2,0,8*S*C^2,16*C^4])),tor=elltors(J),R=ellrank(J));
  ok(tor[1]==3,"torsion");
  ok(valuation(J.disc,19)==0,"bad reduction at 19");
  if(!isrank1,
    ok(R[2]==0,"rank upper bound");      \\ rank 0: J(Q)=C_3=2J(Q)
    print([i,j,"conic (-m,-kd/m)_19=",hilbert(-m,-k*d/m,19),"torsion",tor[1],"rank bounds",R[1..2]]),
    \\ rank at most one, no 2-torsion and s=0: the 2-Selmer group has dimension one
    ok(R[2]==1&&R[3]==0,"rank upper bound");
    my(g=ell2cover(J));ok(#g==1,"Selmer basis");
    my(Rq=g[1][1],A=simplify(g[1][2][1]*y^2));
    ok(type(A)=="t_POL"&&variable(A)==x&&poldegree(A,y)==0&&poldegree(A,x)<=4,"shape of the covering map");
    \\ X=A(x)/y^2 sends exactly the four points with y=0 to the origin
    ok(polresultant(A,Rq,x)!=0,"common root");
    \\ a simple root of the quartic modulo 19 lifts to Q_19, so the class dies at 19
    ok(denominator(content(Rq))==1&&content(Rq)%19!=0,"integrality at 19");
    my(rt=polrootsmod(Rq,19),simple=0);
    foreach(rt,a,if(subst(deriv(Rq),x,lift(a))%19!=0,simple=1));
    ok(simple,"no simple root at 19");
    print([i,j,"conic (-m,-kd/m)_19=",hilbert(-m,-k*d/m,19),"torsion",tor[1],"rank bounds",R[1..3],"quartic roots mod 19",lift(rt)]));
};
case(3,4,0);case(2,4,0);case(1,4,1);
print("PASS ",checks," checks");
