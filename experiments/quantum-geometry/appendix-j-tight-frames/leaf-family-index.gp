\\ Index four of the direction torsor on the fifteen leaf circles (PARI/GP 2.15.4).
\\ Run with: gp -q leaf-family-index.gp
default(recover,0);default(parisizemax,2000000000);
V=[4,24,25,88;32,-12,14,2;10,30,29,-4];q=matdiagonal([1,7,7])/7884;G=V~*q*V;
checks=0;
ok(c,msg)=if(!c,print("FAIL ",msg);quit(1));checks++;
cross(A,B)=[A[2]*B[3]-A[3]*B[2],A[3]*B[1]-A[1]*B[3],A[1]*B[2]-A[2]*B[1]]~;
\\ Reflect anchor j in the q-plane of the two anchors other than i,j: only the entry (i,j) changes.
reflected(i,j)={my(kl=setminus([1,2,3,4],Set([i,j])),Z=matrix(3,2,a,b,V[a,kl[b]]),U=V);
  U[,j]=(2*Z*(Z~*q*Z)^-1*Z~*q-matid(3))*V[,j];U};
\\ Original leaf circle (leaf i, centre j): v(t)=d u+((1-219t^2)e+2th)/(1+219t^2).
circ(i,j)={my(w=V[,i],u=V[,j],d=w~*q*u,e=w-d*u,h=7/(6*7884)*q^-1*cross(u,w));[d,u,e,h]};
vt(c,t)=c[1]*c[2]+((1-219*t^2)*c[3]+2*t*c[4])/(1+219*t^2);
\\ Data of the direction fibre of four anchors U in the metric Q, with D0 = 7/3 Q^-1 - sum a a^T.
fibre(D,Q)={my(T=D*Q,K=Q-D^-1,S=trace((T-1)^2)/2,C=matdet(T-1)/2);[T,K,S,C]};
\\ smooth fibre: D invertible, DQ simple spectrum, C nonzero (Lemma 1 of fixed-anchor-table-count.md)
smooth(D,Q)={my(F=fibre(D,Q));matdet(D)!=0&&poldisc(charpoly(F[1]))!=0&&F[4]!=0};
\\ Hilbert symbol test: the conic x^T K x = 0 has a Q_p-point iff (-m,-k det K/m)_p = 1.
conic(K,p)={my(k=K[1,1],m=matdet(K[1..2,1..2]),d=matdet(K));ok(k!=0&&m!=0&&d!=0,"diagonalization");hilbert(-m,-k*d/m,p)};
\\ a root in Z_p of an integral polynomial g, certified by Hensel: v(g(a)) > 2 v(g'(a))
padicroot(g,p)={my(R=polrootspadic(g,p,8));
  foreach(R,r,my(a=truncate(r));if(valuation(subst(g,x,a),p)>2*valuation(subst(deriv(g),x,a),p),return(a)));-1};

\\ ---------------------------------------------------------------- 1. two new fibre certificates
\\ (a) the edge 23 changed: reflect anchor 3 in the plane of anchors 1,4.
U23=reflected(2,3);
{for(a=1,4,for(b=1,4,if(Set([a,b])==Set([2,3]),ok((U23~*q*U23)[a,b]!=G[a,b],"entry 23 unchanged"),
  ok((U23~*q*U23)[a,b]==G[a,b],"other entry changed"))));}
\\ reflecting anchor 2 instead gives the same Gram matrix, hence an isometric configuration
ok(reflected(3,2)~*q*reflected(3,2)==U23~*q*U23,"two endpoints");
cert(U,p,rank1)={my(D=7/3*q^-1-U*U~,F=fibre(D,q),K=F[2],S=F[3],C=F[4]);
  ok(smooth(D,q),"smooth fibre");
  ok(conic(K,p)==-1,"the first cone has no point over Q_p");
  my(J=ellminimalmodel(ellinit([0,S^2,0,8*S*C^2,16*C^4])),tor=elltors(J),R=ellrank(J));
  ok(tor[1]==3,"torsion of order three");
  if(!rank1,ok(R[2]==0,"rank upper bound zero");print("  rank bounds ",R[1..2],", torsion ",tor[1],", cone split at ",p,": no");return(0));
  \\ rank at most one, no 2-torsion, s = 0: Sel_2(J) has dimension one
  ok(R[2]==1&&R[3]==0,"rank upper bound one with s = 0");
  my(g=ell2cover(J));ok(#g==1,"Selmer basis");
  my(Rq=g[1][1],A=simplify(g[1][2][1]*y^2));
  ok(type(A)=="t_POL"&&variable(A)==x&&poldegree(A,y)==0&&poldegree(A,x)<=4,"shape of the covering map");
  ok(polresultant(A,Rq,x)!=0,"common root");   \\ the fibre over the origin is {y = 0}
  my(Ri=Rq*denominator(content(Rq)),r=padicroot(Ri,p));
  ok(r>=0,"no p-adic root of the covering quartic");
  print("  rank bounds ",R[1..3],", torsion ",tor[1],", cone split at ",p,": no, root of the 2-cover quartic: ",r," + O(",p,"^k)");
  0};
print("edge 23 fibre:");cert(U23,35773957,1);
\\ (b) leaf 1, centre 4 at t = -3
c14=circ(1,4);U14=V;U14[,1]=vt(c14,-3);
print("leaf 1, centre 4, t = -3:");cert(U14,19,0);

\\ ---------------------------------------------------------------- 2. one index-four fibre on each original circle
\\ [leaf, centre, changed edge (endpoint y), t0]; the fibre at t0 reflects the leaf in the plane of
\\ the centre and the remaining anchor, which changes only the edge between the leaf and y.
rows=[[1,2,4,-19/3989],[1,3,4,-228/35623],[2,1,4,57/12463],[2,3,4,228/35623],[2,4,3,12318/13253],[3,1,4,-57/12463],[3,2,4,19/3989],[3,4,2,-23/307],[4,1,2,-207/662],[4,2,1,1167/2540],[4,3,1,389/4]];
{foreach(rows,r,my(i=r[1],j=r[2],yy=r[3],t0=r[4],c=circ(i,j),U=reflected(yy,i),W=V);
  ok(vt(c,t0)==U[,i],"parameter of the reflected leaf");
  W[,i]=vt(c,t0);ok(smooth(7/3*q^-1-W*W~,q),"smooth fibre on the circle");
  \\ the same Gram matrix as a certified configuration: edges 14,24,34 of reflected-fibre-index.md, edge 23 above
  my(e=Set([i,yy]),ref=if(e==Set([2,3]),U23,reflected(vecmin(Vec(e)),4)));
  ok(W~*q*W==ref~*q*ref,"Gram matrix of a certified fibre");
  print("  original (",i,",",j,"): t0 = ",t0,", the fibre of the changed edge ",Vec(e)));}
W=V;W[,1]=vt(c14,-3);ok(smooth(7/3*q^-1-W*W~,q),"smooth fibre at t=-3");
print("  original (1,4): t0 = -3");

\\ ---------------------------------------------------------------- 3. the reversed circles
g=G*7884;   \\ integer Gram numerators
\\ metric of the three fixed anchors (centre first), the entry between the other two reversed by sg
metric(i,j,sg)={my(kl=setminus([1..4],Set([i,j])),o=concat([j],kl));matrix(3,3,k,l,g[o[k],o[l]]*if(k+l==5,sg,1))/7884};
\\ (a) a rational leaf exists iff A + <-(1-d^2)> is isotropic, A the metric on the q-orthogonal of the centre
leafclass(i,j,sg,p)={my(Q=metric(i,j,sg),d=g[i,j]/7884,Z=matker(Mat(Q[1,])),A=Z~*Q*Z,a1=A[1,1],a2=matdet(A)/a1);
  hilbert(-a1*a2,a1*(1-d^2),p)};
obst=[[1,3,17],[1,4,181],[2,1,127],[2,3,29],[2,4,107],[3,1,17],[3,2,79],[4,1,191],[4,2,107]];
{foreach(obst,r,ok(leafclass(r[1],r[2],-1,r[3])==-1,"local obstruction to a reversed leaf"));}
\\ the three remaining choices: explicit rational leaves (the vectors e of leaf_circles.py)
REV=[[1,2,[25975682/25651251,-167972/117129,-8086/117129]~],[3,4,[-123332/1784193,7980/8147,263/8147]~],[4,3,[-1613161/1094781,8799/19996,33725/19996]~]];
{foreach(REV,r,my(i=r[1],j=r[2],Q=metric(i,j,-1),d=g[i,j]/7884,e=r[3],u=[1,0,0]~);
  ok(u~*Q*e==0&&e~*Q*e==1-d^2,"rational reversed leaf");
  \\ (b) the first cone at t = -50 has no Q_p-point
  my(h=cross(Q*u,Q*e),k0=h~*Q*h/(e~*Q*e),t=-50,v=d*u+((1-k0*t^2)*e+2*t*h)/(1+k0*t^2),
     D=7/3*Q^-1-matid(3)-v*v~,p=if(i==1,181,if(i==3,5,241)));
  ok(v~*Q*v==1&&v~*Q*u==d,"leaf on the circle");
  ok(conic(Q-D^-1,p)==-1,"the reversed first cone has no point over Q_p at t = -50");
  print("  reversed (",i,",",j,"): rational leaf, cone at t = -50 has no point over Q_",p));}
print("PASS ",checks," checks");
quit
